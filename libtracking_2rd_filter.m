function [ filter_data ] = libtracking_2rd_filter( filter_data)
%TRACKING_2RD_FILTER Compute the DLL and PLL filter using the 2rd DLL/PLL
%presented in Kay Borre book
%   Detailed explanation goes here

    %% Implement code loop filter (DLL) and generate NCO command
    filter_data.code_nco = filter_data.d_old_code_nco + ... 
        (filter_data.d_tau2_code/filter_data.d_tau1_code)*(filter_data.code_error - filter_data.d_old_code_error) + ...
        filter_data.code_error * (filter_data.d_pdi_code/filter_data.d_tau1_code);

	filter_data.d_old_code_nco   = filter_data.code_nco;
	filter_data.d_old_code_error = filter_data.code_error; %[chips]
    
    
    %% Implement carrier loop filter (PLL) and generate NCO command
    filter_data.carr_nco = filter_data.d_old_carr_nco+ ...
        (filter_data.d_tau2_carr/filter_data.d_tau1_carr)*(filter_data.carr_error - filter_data.d_old_carr_error) + ...
        filter_data.carr_error * (filter_data.d_pdi_carr/filter_data.d_tau1_carr);
	filter_data.d_old_carr_nco   = filter_data.carr_nco;
	filter_data.d_old_carr_error = filter_data.carr_error;
end