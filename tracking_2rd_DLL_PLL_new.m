function [trk_data] = tracking_2rd_DLL_PLL_new( rawSignal,settings, trk_data)
%TRACKING Summary of this function goes here
%   Detailed explanation goes here
if trk_data.pull_in_flag==1
    % correct the code phase according to the delay between acq and trk
    acq_trk_diff_samples=trk_data.pull_in_sample_stamp-trk_data.acq_sample_stamp;
    %     acq_trk_diff_seconds=acq_trk_diff_samples/settings.samplingFreq;
    % doppler effect
    % Fd=(C/(C+Vr))*F
    radial_velocity=(settings.GPS_L1_FREQ_HZ+trk_data.acq_Doppler_Hz)/settings.GPS_L1_FREQ_HZ;
    % new chip and prn sequence periods based on acq Doppler
    code_freq_mod=radial_velocity*settings.codeFreqBasis;
    T_chip_mod_seconds=1/code_freq_mod;
    T_prn_mod_seconds=T_chip_mod_seconds*settings.codeLength;
    T_prn_mod_samples=T_prn_mod_seconds*settings.samplingFreq;
    %compute the code phase chips prediction
    
    delta_T_prn_samples=mod(acq_trk_diff_samples,T_prn_mod_samples);
    delay_correction_samples=T_prn_mod_samples-delta_T_prn_samples;
    trk_data.acq_code_delay_samples=round(trk_data.acq_code_delay_samples-delay_correction_samples);
    if (trk_data.acq_code_delay_samples<0)
        trk_data.acq_code_delay_samples=trk_data.acq_code_delay_samples+T_prn_mod_samples;
    end
    
    % generate and save local PRN code (1 sample per chip)
    trk_data.local_code=codegengpsca(trk_data.SV_ID);
    trk_data.local_code(settings.codeLength+1)=trk_data.local_code(1);
    
    % code_phase_step_per_sample = T_sample/T_chip
    trk_data.d_code_phase_step_chips = code_freq_mod / settings.samplingFreq; %chips per sample
    trk_data.d_code_freq=code_freq_mod;
    trk_data.d_rem_code_phase=0;
    trk_data.d_early_late_spc=0.5;
    trk_data.d_rem_carr_phase=0;
    trk_data.rem_code_phase_chips=0;
    trk_data.rem_code_phase_samples=0;
    
    %% DLL/PLL filter design
    trk_data.filter_data = init_libtracking_2rd_filter(settings.DLL_BW, settings.PLL_BW, settings.DLL_dumping, settings.PLL_dumping);
    %% GNURadio emulation: the incoming data stream is aligned with the
    % local PRN replica by means of discarting the same number of
    % samples of the predicted code delay.
    trk_data.consume_each_samples=round(trk_data.acq_code_delay_samples);
    trk_data.next_prn_length_samples=round(T_prn_mod_samples);
    trk_data.d_carrier_doppler=trk_data.acq_Doppler_Hz;
    trk_data.loop_index=0;
    trk_data.pull_in_flag=0;
    trk_data.carrier_phase=0;
else
    
    %% Apply the last PRN period length prediction to the current processing block size
    current_prn_length_samples=trk_data.next_prn_length_samples;
    
    %% ######## UPDATE LOCAL CODE REPLICA #######
    % unified loop for E, P, L code vectors
    d_early_code=zeros(current_prn_length_samples,1);
    d_prompt_code=zeros(current_prn_length_samples,1);
    d_late_code=zeros(current_prn_length_samples,1);
    tcode=-trk_data.rem_code_phase_chips;
    for k=1:1:current_prn_length_samples
        associated_chip_index=1+round(mod(tcode-trk_data.d_early_late_spc,settings.codeLength));
        d_early_code(k) = trk_data.local_code(associated_chip_index);
        associated_chip_index = 1+round(mod(tcode, settings.codeLength));
        d_prompt_code(k) = trk_data.local_code(associated_chip_index);
        associated_chip_index = 1+round(mod(tcode+trk_data.d_early_late_spc, settings.codeLength));
        d_late_code(k) = trk_data.local_code(associated_chip_index);
        tcode=tcode + trk_data.d_code_phase_step_chips;
    end
    trk_data.d_rem_code_phase=mod(tcode, settings.codeLength);
    %% ######## UPDATE LOCAL CARRIER #######
    d_carr_sign=zeros(current_prn_length_samples,1);
    phase_step = (2*pi*trk_data.d_carrier_doppler)/settings.samplingFreq;
    phase=trk_data.d_rem_carr_phase;
    for k=1:1:current_prn_length_samples
        d_carr_sign(k) = cos(phase)-sin(phase)*1i;
        phase = phase + phase_step;
        phase=mod(phase,2*pi);
    end
    trk_data.d_rem_carr_phase=phase;
    carrier_cycles = -trk_data.d_carrier_doppler*current_prn_length_samples;
    
    %% ######### perform Early, Prompt and Late correlation
    d_Early=0;
    d_Prompt=0;
    d_Late=0;
    for k=1:1:current_prn_length_samples
        %Perform the carrier wipe-off
        bb_signal_sample(k) = rawSignal(k) * d_carr_sign(k);
        % Now get early, late, and prompt values for each
        d_Early = d_Early+bb_signal_sample(k)*d_early_code(k);
        d_Prompt =d_Prompt+ bb_signal_sample(k)*d_prompt_code(k);
        d_Late = d_Late+bb_signal_sample(k)*d_late_code(k);
    end
    
    %debug
    %     [prompt_corr,lag_p]=xcorr(bb_signal_sample,d_prompt_code);
    %     [late_corr,lag_l]=xcorr(bb_signal_sample,d_late_code);
    %     [early_corr,lag_e]=xcorr(bb_signal_sample,d_early_code);
    %
    %     figure;
    %     plot(lag_e./settings.samplingFreq,abs(early_corr)./max(abs(early_corr)),'r');
    %     hold on;
    %     plot(lag_p./settings.samplingFreq,abs(prompt_corr)./max(abs(prompt_corr)),'g');
    %     plot(lag_l./settings.samplingFreq,abs(late_corr)./max(abs(late_corr)),'b');
    %
    %     Fchip=1.023e6;
    %     Tchip=1/Fchip;
    %     axis([-2*Tchip 2*Tchip 0 1]);
    %     pause
    %% save results
    trk_data.loop_index=trk_data.loop_index+1;
    trk_data.d_Early_dump(trk_data.loop_index,1)=abs(d_Early);
    trk_data.d_Prompt_dump(trk_data.loop_index,1)=abs(d_Prompt);
    trk_data.d_Late_dump(trk_data.loop_index,1)=abs(d_Late);
    trk_data.d_Prompt_I(trk_data.loop_index,1)=real(d_Prompt);
    trk_data.d_Prompt_Q(trk_data.loop_index,1)=imag(d_Prompt);
    trk_data.d_rem_code_phase_rec(trk_data.loop_index,1)=trk_data.d_rem_code_phase;
    trk_data.d_carrier_freq(trk_data.loop_index,1)=trk_data.d_carrier_doppler;
    trk_data.carrier_phase=trk_data.carrier_phase+trk_data.d_rem_carr_phase;

    
    %% DLL and PLL discriminator
    % Compute DLL error
    trk_data.filter_data.code_error=dll_nc_e_minus_l_normalized(d_Early,d_Late);
    % Compute PLL error
    trk_data.filter_data.carr_error=pll_cloop_two_quadrant_atan(d_Prompt)/(2*pi); % error is in Hz
    
    %% DLL and PLL filter
    trk_data.filter_data=libtracking_2rd_filter(trk_data.filter_data);
    trk_data.code_error(trk_data.loop_index,1)=trk_data.filter_data.code_error;
    trk_data.carr_error(trk_data.loop_index,1)=trk_data.filter_data.carr_error;
    
    %% Process DLL NCO command
    % Modify code freq based on DLL NCO command
    trk_data.d_code_freq = settings.codeFreqBasis - trk_data.filter_data.code_nco;
    % Update the phasestep based on code freq (variable) and
    % sampling frequency (fixed)
    % d_code_phase_step_chips = T_sample/T_chip
    trk_data.d_code_phase_step_chips = trk_data.d_code_freq / settings.samplingFreq; %chips per sample
    
    %% Process PLL command
    % Modify carrier freq based on PLL NCO command
    trk_data.d_carrier_doppler = trk_data.acq_Doppler_Hz + trk_data.filter_data.carr_nco;
    
    % predict the next loop PRN period length prediction
    T_chip_seconds=1/trk_data.d_code_freq;
    T_prn_seconds=T_chip_seconds*settings.codeLength;
    T_prn_samples=T_prn_seconds*settings.samplingFreq;
    K_blk=T_prn_samples+trk_data.rem_code_phase_samples;
        
    %% End of GNURadio work: emulate consume_each
     trk_data.next_prn_length_samples=floor(K_blk);
    trk_data.consume_each_samples= trk_data.next_prn_length_samples;
   
    trk_data.rem_code_phase_samples=K_blk-trk_data.next_prn_length_samples;
     trk_data.rem_code_phase_chips=(trk_data.d_code_freq * trk_data.rem_code_phase_samples) / settings.samplingFreq;
     
    trk_data.hist_rem_code_phase_samples(trk_data.loop_index,1) = trk_data.rem_code_phase_samples; % // rounding error < 1 sample
    
    if (trk_data.loop_index==1) 
        trk_data.acc_carrier_phase(trk_data.loop_index,1)=0;
        trk_data.hist_prn_start_samples(trk_data.loop_index,1)=0;
    else
        trk_data.acc_carrier_phase(trk_data.loop_index,1)=trk_data.acc_carrier_phase(trk_data.loop_index-1,1)+carrier_cycles;
        trk_data.hist_prn_start_samples(trk_data.loop_index,1) =trk_data.hist_prn_start_samples(trk_data.loop_index-1,1)+trk_data.next_prn_length_samples;
    end

    
end
end

