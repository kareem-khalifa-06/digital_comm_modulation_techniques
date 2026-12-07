clc; clear; close all;
addpath('../common');
rng(1);
tic

% =========================================================================
% Predictions before running (N = 1e6 bits at Eb/N0 = 8 dB):
% - Linear Eb/N0 = 10^(8/10) ≈ 6.3096
% - Theoretical BER: Pb = Q(sqrt(2 * 6.3096)) = Q(3.5523) ≈ 1.909e-4
% - Expected errors at 8 dB: nErr = N * Pb = 1e6 * 1.909e-4 ≈ 191 errors
% - Precision / relative scatter at 8 dB: 1 / sqrt(191) ≈ 0.072 (about ±7.2%)
% =========================================================================

Eb = 1;
N = 1e6;
EbNo_dB_vec = 0:1:8;
numPts = length(EbNo_dB_vec);

nErr_vec = zeros(1, numPts);
ber_sim = zeros(1, numPts);

fprintf('Eb/N0 (dB) | Eb/N0 (lin) |   nErr   |   BER_sim  \n');
fprintf('-------------------------------------------------\n');

for k = 1:numPts
    EbNo_dB = EbNo_dB_vec(k);
    EbNo_lin = 10^(EbNo_dB / 10);
    
    % Generate bits, map, add AWGN, demap, and count errors
    bits = randi([0 1], 1, N);
    symbols = bpsk_mapper(bits, Eb);
    y = add_awgn(symbols, Eb, EbNo_dB);
    rxBits = bpsk_demapper(y);
    
    [nErr_vec(k), ber_sim(k)] = count_errors(bits, rxBits);
    
    fprintf('   %4.1f    |   %7.4f   | %8d | %.4e\n', ...
            EbNo_dB, EbNo_lin, nErr_vec(k), ber_sim(k));
end

% Smooth theoretical BER curve on finer axis
EbNo_dB_fine = 0:0.1:10;
EbNo_lin_fine = 10.^(EbNo_dB_fine / 10);
ber_theory = q_func(sqrt(2 * EbNo_lin_fine));

% Plot simulation (markers) and theory (line)
figure(1);
semilogy(EbNo_dB_vec, ber_sim, 'o', 'LineWidth', 1.5, 'MarkerSize', 7);
hold on;
semilogy(EbNo_dB_fine, ber_theory, '-', 'LineWidth', 1.5);
grid on;
ylim([1e-5 1]);
xlabel('E_b/N_0 (dB)');
ylabel('Bit Error Rate (BER)');
title('BPSK Bit Error Rate in AWGN: Simulation vs. Theory');
legend('Simulated BER', 'Theoretical BER: Q(\surd(2E_b/N_0))', 'Location', 'southwest');

toc