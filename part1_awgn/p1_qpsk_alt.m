clc; clear; close all;
addpath('../common');
rng(1);
tic

% =========================================================================
% Paper Derivation of Exact BER for Figure 3 QPSK:
%   1) Let p = Q(sqrt(2 * Eb / N0)) be the probability that AWGN pushes one
%      orthogonal axis (I or Q) across its zero threshold. Because nI and nQ
%      are independent, axis errors occur independently with probability p:
%        - No axis error:    P = (1 - p)^2
%        - I error only:     P = p * (1 - p)
%        - Q error only:     P = (1 - p) * p
%        - Both I & Q error: P = p^2
%
%   2) Number of bit errors in each of the four cases (for any sent symbol):
%        - No axis error:    b0_hat = b0, qBit_hat = qBit -> b1_hat = b1 -> 0 bit errors.
%        - I error only:     b0_hat flips (1 error), qBit_hat is right, so
%                            b1_hat = xor(b0_hat, qBit) also flips (1 error) -> 2 bit errors!
%        - Q error only:     b0_hat is right (0 errors), qBit_hat flips, so
%                            b1_hat = xor(b0, qBit_hat) flips (1 error) -> 1 bit error.
%        - Both I & Q error: both b0_hat and qBit_hat flip, so their XOR
%                            b1_hat = xor(~b0, ~qBit) = xor(b0, qBit) stays
%                            unchanged! -> 1 bit error (only b0 is wrong).
%
%   3) Expected bit errors per 2-bit symbol:
%        E[bit errors] = 0*(1 - p)^2 + 2*p*(1 - p) + 1*(1 - p)*p + 1*p^2
%                      = 2p - 2p^2 + p - p^2 + p^2
%                      = 3p - 2p^2
%      Dividing by 2 bits per symbol gives the EXACT BER:
%        Pb_fig3 = (3p - 2p^2) / 2 = 1.5 * p - p^2
%      High-SNR limit (as p -> 0, p^2 becomes negligible):
%        Pb_fig3 ≈ 1.5 * p = (3/2) * Q(sqrt(2 * Eb / N0))
% =========================================================================

% =========================================================================
% Predictions Before Running:
% 1) High-SNR BER factor vs. Gray QPSK:
%    At high SNR, Pb_fig3 / Pb_gray -> (1.5 * p) / p = 1.5 (50% higher BER).
% 2) Horizontal dB gap at BER = 1e-3:
%    Solving 1.5*p - p^2 = 1e-3 gives p ≈ 6.670e-4.
%    For Gray QPSK at BER = 1e-3: Q(sqrt(2*Eb/N0)) = 1e-3 -> Eb/N0 ≈ 6.79 dB.
%    For Fig. 3 at BER = 1e-3:   Q(sqrt(2*Eb/N0)) = 6.670e-4 -> sqrt(2*Eb/N0) ≈ 3.2085
%    -> Eb/N0 = 3.2085^2 / 2 ≈ 5.147 -> 10*log10(5.147) ≈ 7.12 dB.
%    Horizontal gap = 7.12 - 6.79 ≈ +0.33 dB (Fig. 3 sits ~0.33 dB to the right).
% 3) Exact vs. high-SNR fit:
%    The simulation will land EXACTLY on the derived formula Pb = 1.5*p - p^2
%    across ALL SNRs (including 0 dB!), because the derivation accounted for
%    all four disjoint error events (including simultaneous I and Q errors),
%    making no union-bound or nearest-neighbour approximations.
% =========================================================================

Eb = 1;
Es = 2 * Eb;
N_test = 1e6;

% Step 2: Noiseless round-trip verification for both mappings
testBits = randi([0 1], 1, N_test);
x_gray0 = qpsk_mapper(testBits, Es);
x_alt0  = qpsk_alt_mapper(testBits, Es);

[err_g0, ber_g0] = count_errors(testBits, qpsk_demapper(x_gray0));
[err_a0, ber_a0] = count_errors(testBits, qpsk_alt_demapper(x_alt0));

fprintf('Noiseless Gray QPSK  -> mean(|x|^2) = %.4f | nErr = %d | BER = %.4e\n', ...
        mean(abs(x_gray0).^2), err_g0, ber_g0);
fprintf('Noiseless Fig.3 QPSK -> mean(|x|^2) = %.4f | nErr = %d | BER = %.4e\n\n', ...
        mean(abs(x_alt0).^2), err_a0, ber_a0);

% Step 3: Gray check (counter-clockwise around circle: -I-Q -> +I-Q -> +I+Q -> -I+Q)
pairs = [0 0; 1 0; 1 1; 0 1];
syms_g = qpsk_mapper(reshape(pairs.', 1, []), Es);
syms_a = qpsk_alt_mapper(reshape(pairs.', 1, []), Es);

% Order points by angle: -135 deg, -45 deg, +45 deg, +135 deg
[~, idx_g] = sort(angle(syms_g));
[~, idx_a] = sort(angle(syms_a));
labels_g = pairs(idx_g, :);
labels_a = pairs(idx_a, :);

fprintf('Edge (CCW)          | Fig. 2 (Gray) Dist | Fig. 3 (Alt) Dist\n');
fprintf('--------------------------------------------------------------\n');
for e = 1:4
    e_next = mod(e, 4) + 1;
    d_g = sum(labels_g(e, :) ~= labels_g(e_next, :));
    d_a = sum(labels_a(e, :) ~= labels_a(e_next, :));
    fprintf('Point %d -> Point %d  |         %d          |         %d\n', ...
            e, e_next, d_g, d_a);
end
fprintf('\n');

% Step 4: Batch BER sweep over 0:1:10 dB
Nb = 1.2e6;
maxBits = 3e7;
EbNo_dB_vec = 0:1:10;
numPts = length(EbNo_dB_vec);

ber_gray_sim = zeros(1, numPts);
ber_alt_sim  = zeros(1, numPts);

fprintf('Eb/N0 (dB) | Gray Sim BER | Fig.3 Sim BER | Fig.3 Exact (1.5p - p^2)\n');
fprintf('----------------------------------------------------------------------\n');

for k = 1:numPts
    EbNo_dB = EbNo_dB_vec(k);
    
    % Gray QPSK batch loop
    nErrG = 0; nBitsG = 0;
    while nErrG < 100 && nBitsG < maxBits
        bits = randi([0 1], 1, Nb);
        x = qpsk_mapper(bits, Es);
        y = add_awgn(x, Eb, EbNo_dB);
        rx = qpsk_demapper(y);
        [e, ~] = count_errors(bits, rx);
        nErrG = nErrG + e;
        nBitsG = nBitsG + Nb;
    end
    ber_gray_sim(k) = nErrG / nBitsG;
    
    % Fig. 3 QPSK batch loop
    nErrA = 0; nBitsA = 0;
    while nErrA < 100 && nBitsA < maxBits
        bits = randi([0 1], 1, Nb);
        x = qpsk_alt_mapper(bits, Es);
        y = add_awgn(x, Eb, EbNo_dB);
        rx = qpsk_alt_demapper(y);
        [e, ~] = count_errors(bits, rx);
        nErrA = nErrA + e;
        nBitsA = nBitsA + Nb;
    end
    ber_alt_sim(k) = nErrA / nBitsA;
    
    p_pt = q_func(sqrt(2 * 10^(EbNo_dB / 10)));
    ber_alt_exact_pt = 1.5 * p_pt - p_pt^2;
    
    fprintf('   %4.1f    |  %.4e  |  %.4e   |        %.4e\n', ...
            EbNo_dB, ber_gray_sim(k), ber_alt_sim(k), ber_alt_exact_pt);
end

ber_gray_sim(ber_gray_sim == 0) = NaN;
ber_alt_sim(ber_alt_sim == 0) = NaN;

% Theory curves
EbNo_dB_fine = 0:0.1:10;
EbNo_lin_fine = 10.^(EbNo_dB_fine / 10);
p_fine = q_func(sqrt(2 * EbNo_lin_fine));
ber_bpsk_theory = p_fine;
ber_alt_theory  = 1.5 * p_fine - p_fine.^2;

figure(1);
semilogy(EbNo_dB_vec, ber_gray_sim, 'o', 'LineWidth', 1.5, 'MarkerSize', 7);
hold on;
semilogy(EbNo_dB_vec, ber_alt_sim, 's', 'LineWidth', 1.5, 'MarkerSize', 7);
semilogy(EbNo_dB_fine, ber_bpsk_theory, '-', 'LineWidth', 1.5);
semilogy(EbNo_dB_fine, ber_alt_theory, '--', 'LineWidth', 1.5);
grid on;
ylim([1e-6 1]);
xlim([0 10]);
xlabel('E_b/N_0 (dB)');
ylabel('Bit Error Rate (BER)');
title('QPSK Bit Mapping Comparison: Fig. 2 (Gray) vs. Fig. 3 (Non-Gray)');
legend('Fig. 2 Gray QPSK (Sim)', 'Fig. 3 Alt QPSK (Sim)', ...
       'BPSK / Gray Theory: p', 'Fig. 3 Exact Theory: 1.5p - p^2', ...
       'Location', 'southwest');

toc

% =========================================================================
% Report Comments:
% 1) What changed: Changing the bit assignment from Gray coding (Fig. 2) to
%    non-Gray coding (Fig. 3) increased the BER by 50% at high SNR (1.5p vs. p),
%    shifting the BER curve ~0.33 dB to the right at BER = 1e-3.
% 2) What didn't change: The constellation geometry, symbol energy Es, AWGN noise
%    statistics, and Symbol Error Rate (SER = 2p - p^2) remained completely identical.
% 3) Takeaway for choosing a bit mapping: Because adjacent constellation boundaries
%    dominate noise-induced errors, assigning Gray labels so adjacent points differ
%    by only one bit minimizes bit errors per symbol error without any extra power
%    or bandwidth cost.
% =========================================================================