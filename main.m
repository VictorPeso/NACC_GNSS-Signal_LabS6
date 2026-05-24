%######### JAVIER ARRIBAS 2011 #####################################
%######### SIMPLE ACQUISITION AND TRACKING LOOP TO SIMULATE    #####
%######### GNSS-SDR BEHAVIOR. GNURADIO BLOCK PROCESSING STYLE. #####
%###################################################################

%---- MATLAB INIT -----------------
clear all;
close all;
addpath('./libs');
%% ---- PARAMETERS DEFINITIONS ------
% Intermediate, sampling and code frequencies
settings.skipNumberOfBytes     = 0;
settings.IF                 = 0;      %[Hz]
settings.samplingFreq       = 6000000;%[Hz]
settings.codeFreqBasis      = 1.023e6;%[Hz]
% Define number of chips in a code period
settings.codeLength         = 1023;
settings.GPS_L1_FREQ_HZ	= 1.57542e9;
settings.prn_period_samples=ceil((1/settings.codeFreqBasis)*settings.codeLength*settings.samplingFreq);
settings.non_coherent_ms=1;
%% Acquisition settings ===================================================
% Skips acquisition in the script postProcessing.m if set to 1
settings.skipAcquisition    = 0;
% List of satellites to look for. Some satellites can be excluded to speed
% up acquisition
settings.acqSatelliteList   = 1:31;         %[PRN numbers]
% Band around IF to search for satellite signal. Depends on max Doppler
settings.acqSearchBand      = 10;           %[kHz]
% Threshold for the signal presence decision rule
settings.acqThreshold       = 2.5;
%% Tracking settings
settings.DLL_BW=8.0; %[Hz]
settings.PLL_BW=35.0; %[Hz]
settings.DLL_dumping=0.705; %[Hz]
settings.PLL_dumping=0.705; %[Hz]

%% signal selection
settings.msToProcess        =2000;        %[ms]
use_simulated_signal=1;
flag_enable_bpsk_data=1;
if use_simulated_signal==0
    %% Raw signal file name and other parameter ===============================
    % This is a "default" name of the data file (signal record) to be used in
    % the post-processing mode
    settings.fileName           = ...
        './signals/180417120737.A_L1E1_8000000Hz_cut_ichar.dat';
    % Data type used to store one sample
    settings.dataType           = 'int8'; %For USRP file_sink complex with 32 bits per sample
    settings.bytes_per_sample   = 2; %1 byte I + 1 byte Q
else
    %% simulate GPS L1 CA signal
    Tsig=(settings.msToProcess+200)*0.001;
    %generate the time vector
    Ts=1/settings.samplingFreq;
    t=0:Ts:(Tsig-Ts);
    Nsamples=length(t);
    % Compute the number of chips that fits in Tsig and store it in num_chips
    num_chips=floor(Tsig/(1/settings.codeFreqBasis));
    numsat=1;
    s_bb_tx=digitGPS_L1_CA(num_chips,settings.samplingFreq,0,numsat,1); 
    
   if (flag_enable_bpsk_data==1)
        data_symbol_period_s=20e-3;
        data_symbol_period_samples=ceil(data_symbol_period_s*settings.samplingFreq);
        bpsk_symbols=2*(rand(ceil(Nsamples/data_symbol_period_samples),1)>0.5)-1;
        bpsk_modulation_samples=kron(bpsk_symbols,ones(data_symbol_period_samples,1));
        s_bb_tx=bpsk_modulation_samples'.*s_bb_tx;
    end
    
    %Define the digitized signal amplitude
    Psig=1;
    Asig=sqrt(Psig);
    % Doppler frequency
    Fd=3.1e3; %[Hz]
    Fd_rate=75; %[Hz/s]
    s_bb_signal_rx=Asig*s_bb_tx.*exp(1j*2*pi*(Fd+(Fd_rate/2).*t).*t);
    true_Doppler_freq_hz=(Fd+Fd_rate*t);
    
    SNR_dB=-22;
    SNR_lin=10^(SNR_dB/10);
    An=sqrt(Asig^2/SNR_lin);
    noise=An*randn(1,Nsamples);
    BB_BW_Hz=settings.samplingFreq/2.01;
    [b,a] = butter(5,BB_BW_Hz/(settings.samplingFreq/2),'low');
    noise=filtfilt(b,a,noise);
    s_bb_rx=s_bb_signal_rx+noise;
    
    RF_BW_Hz=settings.samplingFreq/2;
    Pn=(1/Nsamples)*(noise*noise');
    Psig=(1/Nsamples)*(s_bb_signal_rx*s_bb_signal_rx');
    SNR_estim_dB=10*log10(Psig/Pn);
    disp(['Estimated SNR is ' num2str(SNR_estim_dB) ' vs. desired SNR: ' num2str(SNR_dB) ' [dB]']);
    CN0_estim_dB=SNR_estim_dB+10*log10(RF_BW_Hz);
    disp(['Estimated CN0 is ' num2str(CN0_estim_dB) ' [dBHz]']);
end
%% MAIN LOOP
end_loop=0;
if use_simulated_signal==0
    %---- OPEN FILE -------------------
    fid = fopen (settings.fileName, 'rb');
    fseek(fid, settings.bytes_per_sample*settings.skipNumberOfBytes, 'bof');
end
% ---- tracking parameters -----
trk_data.blksize=settings.prn_period_samples;
%---- SCHEDULER -------------------
acquisition_enabled=1;
trk_data.pull_in_flag=0;
k=0;
current_sample_index=1;
while end_loop==0
    if acquisition_enabled==1
        % signal acquisition
        if use_simulated_signal==0
            [data, samplesRead] = fread(fid, [2, settings.prn_period_samples*22], settings.dataType);
            rawSignal = data(1,:) + data(2,:).*1i; %Inphase and Quadrature
        else
            rawSignal =s_bb_rx(current_sample_index:current_sample_index+settings.prn_period_samples*22-1);
            current_sample_index = current_sample_index+settings.prn_period_samples*22;
        end
        acqResults = acquisition_10ms(rawSignal, settings);
        [acq_test_statistic,SV_ID]=max(acqResults.peakMetric);
        %% acquisition
        if acq_test_statistic>settings.acqThreshold
            acquisition_enabled=0; % enter to tracking mode
            if use_simulated_signal==0
                acq_sample_stamp=ftell(fid)/settings.bytes_per_sample; % save the acquisition sample stamp
            else
                acq_sample_stamp=current_sample_index;
            end
            trk_data.SV_ID=SV_ID;
            if trk_data.pull_in_flag==0
                trk_data.acq_Doppler_Hz=-acqResults.carrFreq(SV_ID);
                trk_data.acq_code_delay_samples=acqResults.codePhase(SV_ID);
                trk_data.acq_sample_stamp=acq_sample_stamp;
                trk_data.pull_in_flag=1;
            end
        end
    else
        %% tracking
        k=k+1;
        if trk_data.pull_in_flag==1
            % random delay between acq -> trk
            %delay_ms=round(rand());
            %fseek(fid,delay_ms*settings.prn_period_samples*settings.bytes_per_sample,'cof');
            delay_ms=0;%300.1345;%0.12;%0.345;
            %fseek(fid,round((delay_ms/1000)*settings.samplingFreq)*settings.bytes_per_sample,'cof');
            %fseek(fid,delay_ms*settings.prn_period_samples*settings.bytes_per_sample,'cof');
            trk_data.acq_sample_stamp=acq_sample_stamp;
            if use_simulated_signal==0
                trk_data.pull_in_sample_stamp=ftell(fid)/settings.bytes_per_sample; % save the current sample stamp
            else
                trk_data.pull_in_sample_stamp=current_sample_index;
            end
        end
        % signal tracking
        trk_block_size_samples= 2*trk_data.blksize;
        if use_simulated_signal==0
            [data, samplesRead] = fread(fid, [2, trk_block_size_samples], settings.dataType);
            rawSignal = data(1,:) + data(2,:).*1i; %Inphase and Quadrature
        else
            rawSignal =s_bb_rx(current_sample_index:current_sample_index+trk_block_size_samples-1);
            current_sample_index = current_sample_index+trk_block_size_samples;
        end
        trk_data=tracking_2rd_DLL_PLL_new(rawSignal,settings, trk_data);
        consume_each(k)=trk_data.consume_each_samples;
        %% GNURadio consume each emulation
        if use_simulated_signal==0
            fseek(fid,(trk_data.consume_each_samples-trk_block_size_samples)*settings.bytes_per_sample,'cof'); % go back to adjust the next fread according to the consume each command
            current_ms(k)=1000*(ftell(fid)/settings.bytes_per_sample)/settings.samplingFreq;
        else
            current_sample_index = current_sample_index + trk_data.consume_each_samples-trk_block_size_samples;
            current_ms(k)=1000*current_sample_index/settings.samplingFreq;
        end
        if current_ms(k)>=settings.msToProcess
            end_loop=1;
        end
    end
end

if use_simulated_signal==0
    fclose(fid);
end

% tracking analisys
figure;
E=trk_data.d_Early_dump;
P=trk_data.d_Prompt_dump;
L=trk_data.d_Late_dump;

plot(current_ms(2:end),[E,P,L],'-*');
title('Correlator''s output (QP2026)');
legend('Early', 'Prompt', 'Late');
xlabel('Time [ms]');
ylabel('abs(xcorr)');

figure;
plot(current_ms(2:end),trk_data.d_Prompt_I,'b');
hold on;
plot(current_ms(2:end),trk_data.d_Prompt_Q,'r');
title('Prompt correlator output (QP2026)');
xlabel('Time [ms]');
ylabel('Correlator output');
legend('In-Phase', 'Quadrature');

figure;
plot(trk_data.d_Prompt_I,trk_data.d_Prompt_Q,'+');
title('Constellation plot (QP2026)');
xlabel('In-Phase');
ylabel('Quadrature');

figure;
plot(current_ms(2:end),trk_data.d_carrier_freq);
if use_simulated_signal==1
    hold on;
    plot(t*1000,true_Doppler_freq_hz,'g');
end
title('Doppler estimation (QP2026)');
xlabel('Time [ms]');
ylabel('[Hz]');

figure;
plot(current_ms(2:end),1023.0*mod((trk_data.hist_rem_code_phase_samples +trk_data.hist_prn_start_samples) / settings.samplingFreq, 1.0e-3)/1000.0);
title('Code Phase estimation (QP2026)');
xlabel('Time [ms]');
ylabel('[Chips]');

