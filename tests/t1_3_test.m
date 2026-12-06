clc; clear; close all;
addpath("../common")
Eb=4;
N=1e6;
bits= randi([0 1],1, N);
x=bpsk_mapper(bits,Eb);
EbN0_dB_vec = [0 3 6 10];
% =========================================================================
% Predictions (Eb = 4, N0 = Eb / 10^(EbN0_dB/10), var(nI) = var(nQ) = N0/2):
% -------------------------------------------------------------------------
% 1) EbN0_dB = 0 dB  -> EbN0 = 1.0000 -> N0 = 4.0000 | var(real) = 2.0000, var(imag) = 2.0000, E[|n|^2] = 4.0000
% 2) EbN0_dB = 3 dB  -> EbN0 ≈ 1.9953 -> N0 ≈ 2.0048 | var(real) ≈ 1.0024, var(imag) ≈ 1.0024, E[|n|^2] ≈ 2.0048
% 3) EbN0_dB = 6 dB  -> EbN0 ≈ 3.9811 -> N0 ≈ 1.0048 | var(real) ≈ 0.5024, var(imag) ≈ 0.5024, E[|n|^2] ≈ 1.0048
% 4) EbN0_dB = 10 dB -> EbN0 = 10.000 -> N0 = 0.4000 | var(real) = 0.2000, var(imag) = 0.2000, E[|n|^2] = 0.4000
% =========================================================================

EbN0_dB_vec = [0 3 6 10];

for k = 1:length(EbN0_dB_vec)
    snr_db = EbN0_dB_vec(k);
    y = add_awgn(x, Eb, snr_db);
    noise = y - x;
    
    var_real = var(real(noise));
    var_imag = var(imag(noise));
    mean_pwr = mean(abs(noise).^2);
    
    fprintf('Eb/N0 = %2d dB | var(real) = %.4f | var(imag) = %.4f | mean(|n|^2) = %.4f\n', ...
            snr_db, var_real, var_imag, mean_pwr);
end