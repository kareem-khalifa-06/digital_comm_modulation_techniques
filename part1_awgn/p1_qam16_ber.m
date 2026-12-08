clc; clear; close all;
addpath('../common');
rng(1);
tic

% =========================================================================
% Predictions before running (Eb = 1, Es = 4*Eb = 4, N = 1e6 bits):
% 1) Position vs. BPSK: The 16-QAM curve sits to the RIGHT of BPSK (requires
%    higher Eb/N0 for the same BER). Comparing arguments inside Q(...):
%    2*(Eb/N0)_BPSK = 0.8*(Eb/N0)_16QAM -> ratio = 2 / 0.8 = 2.5 -> 10*log10(2.5)
%    ≈ +3.98 dB (roughly 4 dB to the right at BER = 1e-3).
% 2) Expected errors at 12 dB:
%    Eb/N0 = 10^(12/10) ≈ 15.8489 -> sqrt(0.8 * 15.8489) = sqrt(12.6791) ≈ 3.5608
%    Pb ≈ (3/4) * Q(3.5608) ≈ 0.75 * 1.849e-4 ≈ 1.387e-4
%    Expected nErr = N * Pb = 1e6 * 1.387e-4 ≈ 139 errors.
% 3) Approximation accuracy at 2 dB vs. 12 dB:
%    Fits much better at 12 dB. At high SNR (12 dB), errors occur almost
%    exclusively between nearest neighbours (distance d), and one symbol error
%    flips only 1 Gray-coded bit. At 2 dB (low SNR), noise frequently pushes
%    symbols past non-adjacent boundaries (flipping 2+ bits per symbol), and
%    nearest-neighbour union bound overcounts corner/edge intersections.
% =========================================================================

Eb = 1;
Es = 4 * Eb;
N = 1e6;

% Step 2: Noiseless round-trip verification
testBits = randi([0 1], 1, N);
testSyms = qam16_mapper(testBits, Es);
[nErr0, ber0] = count_errors(testBits, qam16_demapper(testSyms, Es));
fprintf('Noiseless check -> mean(|x|^2) = %.4f (expected Es = %.1f) | nErr = %d | BER = %.4e\n\n', ...
    mean(abs(testSyms).^2), Es, nErr0, ber0);

% Step 3: BER sweep over Eb/N0 = 0:1:12 dB
EbNo_dB_vec = 0:1:12;
numPts = length(EbNo_dB_vec);

nErr_vec = zeros(1, numPts);
ber_qam16_sim = zeros(1, numPts);

fprintf('Eb/N0 (dB) | 16-QAM nErr | 16-QAM Sim BER | 16-QAM Approx\n');
fprintf('-----------------------------------------------------------\n');

for k = 1:numPts
    EbNo_dB = EbNo_dB_vec(k);
    EbNo_lin = 10^(EbNo_dB / 10);

    bits = randi([0 1], 1, N);
    x = qam16_mapper(bits, Es);
    y = add_awgn(x, Eb, EbNo_dB);
    rxBits = qam16_demapper(y, Es);

    [nErr_vec(k), ber_qam16_sim(k)] = count_errors(bits, rxBits);
    ber_approx_pt = 0.75 * q_func(sqrt(0.8 * EbNo_lin));

    fprintf('   %4.1f    | %11d |   %.4e   |   %.4e\n', ...
        EbNo_dB, nErr_vec(k), ber_qam16_sim(k), ber_approx_pt);
end

% Smooth theoretical / approximation curves
EbNo_dB_fine = 0:0.1:12;
EbNo_lin_fine = 10.^(EbNo_dB_fine / 10);
ber_qam16_approx = 0.75 * q_func(sqrt(0.8 * EbNo_lin_fine));
ber_bpsk_theory  = q_func(sqrt(2 * EbNo_lin_fine));

% Plot simulation markers, 16-QAM approximation, and BPSK theory
figure(1);
semilogy(EbNo_dB_vec, ber_qam16_sim, 'o', 'LineWidth', 1.5, 'MarkerSize', 7);
hold on;
semilogy(EbNo_dB_fine, ber_qam16_approx, '-', 'LineWidth', 1.5);
semilogy(EbNo_dB_fine, ber_bpsk_theory, '--', 'LineWidth', 1.5);
grid on;
ylim([1e-5 1]);
xlabel('E_b/N_0 (dB)');
ylabel('Bit Error Rate (BER)');
title('16-QAM Bit Error Rate in AWGN vs. BPSK');
legend('16-QAM Simulated', '16-QAM Approx: (3/4)Q(\surd(0.8E_b/N_0))', ...
    'BPSK Theory: Q(\surd(2E_b/N_0))', 'Location', 'southwest');

toc