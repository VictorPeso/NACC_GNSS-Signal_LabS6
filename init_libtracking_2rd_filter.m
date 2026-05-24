function [ filter_data ] = init_libtracking_2rd_filter(DLL_BW, PLL_BW, DLL_dumping, PLL_dumping)
%INIT_TRACKING_2RD_FILTER Initialize the DLL/PLL filter coef
%   Initialize the DLL/PLL filter coef
    %% PLL filter design
    d_pllnoisebandwidth=PLL_BW;
    d_plldampingratio=PLL_dumping;
    d_pll_k_factor=0.25;
    %Calculate filter coefficient values
    % Solve natural frequency
    Wn = d_pllnoisebandwidth*8*d_plldampingratio / (4*d_plldampingratio*d_plldampingratio + 1);
    % solve for t1 & t2
    filter_data.d_tau1_carr = d_pll_k_factor / (Wn * Wn);
    filter_data.d_tau2_carr = (2.0 * d_plldampingratio) / Wn;
    filter_data.d_pdi_carr =0.001;
    filter_data.d_old_carr_nco   = 0;
    filter_data.d_old_carr_error = 0;
    
    %% DLL filter design
    d_dllnoisebandwidth=DLL_BW;
    d_dlldampingratio=DLL_dumping;
    d_dll_k_factor=1;
    %Calculate filter coefficient values
    % Solve natural frequency
    Wn = d_dllnoisebandwidth*8*d_dlldampingratio / (4*d_dlldampingratio*d_dlldampingratio + 1);
    % solve for t1 & t2
    filter_data.d_tau1_code = d_dll_k_factor / (Wn * Wn);
    filter_data.d_tau2_code = (2.0 * d_dlldampingratio) / Wn;
    filter_data.d_pdi_code =0.001;

    %% misc initializations
    
    filter_data.d_old_code_nco   = 0;
    filter_data.d_old_code_error = 0;
end

