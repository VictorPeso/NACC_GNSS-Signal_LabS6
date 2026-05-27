function CN0_dBHz = estimate_CN0_option1(prompt_I, prompt_Q, T_int)
    Ps_hat = mean(abs(prompt_I))^2;
    P_hat  = mean(prompt_I.^2 + prompt_Q.^2);
    Pn_hat = P_hat - Ps_hat;

    if Pn_hat <= 0
        CN0_dBHz = NaN;
        return;
    end

    SNR_hat = Ps_hat / Pn_hat;
    CN0_Hz = SNR_hat / T_int;
    CN0_dBHz = 10*log10(CN0_Hz);
end