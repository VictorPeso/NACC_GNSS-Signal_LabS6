function CN0_dBHz = estimate_CN0_moments(prompt_I, prompt_Q, T_int)
    P = prompt_I + 1j*prompt_Q;

    M2 = mean(abs(P).^2);
    M4 = mean(abs(P).^4);

    inside = 2*M2^2 - M4;

    if inside <= 0
        CN0_dBHz = NaN;
        return;
    end

    signal_power = sqrt(inside);
    noise_power = M2 - signal_power;

    if noise_power <= 0
        CN0_dBHz = NaN;
        return;
    end

    SNR_hat = signal_power / noise_power;
    CN0_Hz = SNR_hat / T_int;
    CN0_dBHz = 10*log10(CN0_Hz);
end