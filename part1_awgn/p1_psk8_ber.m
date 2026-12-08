clc; clear; close all;
addpath('../common');
rng(1);
tic

% =========================================================================
% Derivation of 8-PSK High-SNR BER Approximation:
%   On a circle of radius sqrt(Es) with 8 equally spaced points (angle 2*pi/8 = pi/4),
%   the chord distance between adjacent constellation points is:
%       d = 2 * sqrt(Es) * sin(pi / 8)
%   With 2 nearest neighbours per point and per-dimension noise variance sigma^2 = N0/2,
%   the nearest-neighbour symbol error probability is:
%       Ps ≈ 2 * Q(d / (2 * sigma))
%   Substituting d = 2 * sqrt(Es) * sin(pi/8), Es = 3 * Eb, and sigma = sqrt(N0/2):
%       d / (2 * sigma) = sqrt(Es) * sin(pi/8) / sqrt(N0/2)
%                       = sqrt(3 * Eb / (N0 / 2)) * sin(pi/8)
%                       = sqrt(6 * Eb / N0) * sin(pi/8)
%   With Gray coding, 1 symbol error flips ~1 of 3 bits (Pb ≈ Ps / 3), giving:
%       Pb ≈ (2/3) * Q(sqrt(6 * Eb / N0) * sin(pi / 8))
% =========================================================================

% =========================================================================
% Choosing N for at least 100 errors at Eb/N0 = 12 dB:
%   At 12 dB: Eb/N0 = 10^(12/10) ≈ 15.8489
%   Argument: sqrt(6 * 15.8489) * sin(pi/8) = 9.7516 * 0.38268 ≈ 3.7318
%   Pb(12 dB) ≈ (2/3) * Q(3.7318) ≈ (2/3) * 9.506e-5 ≈ 6.337e-5
%   For nErr >= 100: N >= 100 / 6.337e-5 ≈ 1.578e6 bits.
%   Pick N = 3e6 bits (a multiple of 3), yielding ~190 expected errors at 12 dB.
% =========================================================================

% =========================================================================
% Three Predictions Before Running:
% 1) dB gap to QPSK at high SNR:
%    Comparing Q-function arguments: 6 * sin^2(pi/8) * (Eb/N0)_8PSK = 2 * (Eb/N0)_QPSK
%    Since 6 * sin^2(pi/8) = 6 * 0.14645 ≈ 0.8787, the power ratio is 2 / 0.8787 ≈ 2.276,
%    which is 10 * log10(2.276) ≈ +3.57 dB to the right of QPSK/BPSK at high SNR.
% 2) Error count at 12 dB (with N = 3e6 bits):
%    nErr ≈ 3e6 * 6.337e-5 ≈ 190 errors.
% 3) Which is closer to BPSK (8-PSK or 16-QAM)?
%    8-PSK is closer to BPSK (~3.57 dB gap vs. ~3.98 dB gap for 16-QAM, a ~0.41 dB advantage).
% =========================================================================

% =========================================================================
% Carried-Over Written Explanations:
% 1) Why isn't the simulated BER curve a straight line on a log axis?
%    Because BER scales like Q(sqrt(c*Eb/N0)) ~ exp(-c*Eb/(2*N0)), which is
%    exponential in linear Eb/N0 rather than linear in dB. Taking log10(BER)
%    against dB yields a doubly exponential function (-10^(dB/10)), curving
%    steeply downward instead of forming a straight line.
% 2) Why does a 3 dB step halve the noise variance?
%    Since N0 = Eb / 10^(dB/10) and sigma^2 = N0/2, increasing Eb/N0 by +3 dB
%    multiplies the denominator by 10^(3/10) = 10^0.3 ≈ 1.9953 ≈ 2. This halves
%    N0 and therefore halves the per-dimension noise variance sigma^2.
% =========================================================================

Eb = 1;
Es = 3 * Eb;
N = 3e6;

% Noiseless round-trip verification
testBits = randi([0 1], 1, N);
testSyms = psk8_mapper(testBits, Es);
[nErr0, ber0] = count_errors(testBits, psk8_demapper(testSyms));
fprintf('Noiseless check -> mean(|x|^2) = %.4f (expected Es = %.1f) | nErr = %d | BER = %.4e\n\n', ...
    mean(abs(testSyms).^2), Es, nErr0, ber0);

% BER sweep over Eb/N0 = 0:1:12 dB
EbNo_dB_vec = 0:1:12;
numPts = length(EbNo_dB_vec);

nErr_vec = zeros(1, numPts);
ber_psk8_sim = zeros(1, numPts);

fprintf('Eb/N0 (dB) | 8-PSK nErr  | 8-PSK Sim BER  | 8-PSK Approx\n');
fprintf('----------------------------------------------------------\n');

for k = 1:numPts
    EbNo_dB = EbNo_dB_vec(k);
    EbNo_lin = 10^(EbNo_dB / 10);

    bits = randi([0 1], 1, N);
    x = psk8_mapper(bits, Es);
    y = add_awgn(x, Eb, EbNo_dB);
    rxBits = psk8_demapper(y);

    [nErr_vec(k), ber_psk8_sim(k)] = count_errors(bits, rxBits);
    ber_approx_pt = (2/3) * q_func(sqrt(6 * EbNo_lin) * sin(pi / 8));

    fprintf('   %4.1f    | %11d |   %.4e   |   %.4e\n', ...
        EbNo_dB, nErr_vec(k), ber_psk8_sim(k), ber_approx_pt);
end

% Smooth curves on finer axis
EbNo_dB_fine = 0:0.1:12;
EbNo_lin_fine = 10.^(EbNo_dB_fine / 10);
ber_psk8_approx  = (2/3) * q_func(sqrt(6 * EbNo_lin_fine) * sin(pi / 8));
ber_qam16_approx = (3/4) * q_func(sqrt(0.8 * EbNo_lin_fine));
ber_bpsk_theory  = q_func(sqrt(2 * EbNo_lin_fine));

figure(1);
semilogy(EbNo_dB_vec, ber_psk8_sim, 'o', 'LineWidth', 1.5, 'MarkerSize', 7);
hold on;
semilogy(EbNo_dB_fine, ber_psk8_approx, '-', 'LineWidth', 1.5);
semilogy(EbNo_dB_fine, ber_qam16_approx, '-.', 'LineWidth', 1.5);
semilogy(EbNo_dB_fine, ber_bpsk_theory, '--', 'LineWidth', 1.5);
grid on;
ylim([1e-5 1]);
xlabel('E_b/N_0 (dB)');
ylabel('Bit Error Rate (BER)');
title('8-PSK Bit Error Rate in AWGN vs. 16-QAM and BPSK');
legend('8-PSK Simulated', '8-PSK Approx: (2/3)Q(\surd(6E_b/N_0)sin(\pi/8))', ...
    '16-QAM Approx: (3/4)Q(\surd(0.8E_b/N_0))', 'BPSK / QPSK Theory', ...
    'Location', 'southwest');

toc