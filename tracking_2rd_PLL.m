function [trk_data] = tracking_2rd_PLL( rawSignal,settings, trk_data)
%TRACKING Summary of this function goes here
%   Detailed explanation goes here

    if trk_data.initialized==0
        %% DLL/PLL filter design
        trk_data.filter_data = init_libtracking_2rd_filter(2,30,0.705,0.705);
         %% GNURadio emulation: the incoming data stream is aligned with the
         % local PRN replica by means of discarting the same number of
         % samples of the predicted code delay.
        trk_data.d_carrier_doppler=trk_data.acq_Doppler_Hz;
        trk_data.loop_index=0;
        trk_data.carrier_phase=0;
        trk_data.time_s=0;
        trk_data.initialized=1;
    end
        
     %% Apply the last PRN period length prediction to the current processing block size
    current_prn_length_samples=trk_data.next_prn_length_samples;
        
   %% ######## UPDATE LOCAL CARRIER #######
    d_carr_sign=zeros(current_prn_length_samples,1);
    phase_step = (2*pi*trk_data.d_carrier_doppler)/settings.samplingFreq;
    phase=trk_data.d_rem_carr_phase;
     for k=1:1:current_prn_length_samples
         %d_carr_sign(k) = cos(phase)-sin(phase)*1i;
         
         d_carr_sign(k)=exp(-1i*phase);
         phase = phase + phase_step;
         phase=mod(phase,2*pi);
     end
    trk_data.d_rem_carr_phase=phase;
    
    
   %% ######### pget prompt value (sum up the remnant carrier in the correlation interval)
   d_Prompt=0;

     for k=1:1:current_prn_length_samples
        %Perform the carrier wipe-off
        bb_signal_sample = rawSignal(k) * d_carr_sign(k);
        % Now get early, late, and prompt values for each
        d_Prompt =d_Prompt+ bb_signal_sample;
     end
     
    %% save results
    trk_data.loop_index=trk_data.loop_index+1;
    trk_data.d_Prompt_I(trk_data.loop_index,1)=real(d_Prompt);
    trk_data.d_Prompt_Q(trk_data.loop_index,1)=imag(d_Prompt);
    trk_data.d_carrier_freq(trk_data.loop_index,1)=trk_data.d_carrier_doppler;
    trk_data.carrier_phase=trk_data.carrier_phase+trk_data.d_rem_carr_phase;
    trk_data.carrier_phase_rec(trk_data.loop_index,1)=trk_data.carrier_phase;
    trk_data.time_s=trk_data.time_s+current_prn_length_samples/settings.samplingFreq;
    trk_data.loop_time_s(trk_data.loop_index,1)=trk_data.time_s;
    
    %% PLL discriminator
    % Compute PLL error
    trk_data.filter_data.carr_error=pll_cloop_two_quadrant_atan(d_Prompt)/(2*pi); % error is in Hz 
    
    %% PLL filter
    trk_data.filter_data=libtracking_2rd_filter_PLL_only(trk_data.filter_data);
    
    %% Process PLL command
    % Modify carrier freq based on PLL NCO command
    trk_data.d_carrier_doppler = trk_data.acq_Doppler_Hz + trk_data.filter_data.carr_nco;
    
    %% End of GNURadio work: emulate consume_each    
    trk_data.consume_each_samples=current_prn_length_samples;

end

