function [ DLL_error ] = dll_nc_e_minus_l_normalized( early_s1, late_s1 )
%dll_nc_e_minus_l_normalized Non-Coherent Early minus Late normalized DLL error
%   Detailed explanation goes here
	P_early=abs(early_s1);
	P_late=abs(late_s1);
	DLL_error= 0.5*(P_early-P_late)/((P_early+P_late));
    
end

