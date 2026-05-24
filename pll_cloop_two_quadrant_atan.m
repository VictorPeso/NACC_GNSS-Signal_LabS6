function [ PLL_error_radians ] = pll_cloop_two_quadrant_atan( d_Prompt )
%pll_cloop_two_quadrant_atan Costas Loop 2-quadrant arctan discriminator
%   Detailed explanation goes here

    PLL_error_radians=atan(imag(d_Prompt)/real(d_Prompt));
end

