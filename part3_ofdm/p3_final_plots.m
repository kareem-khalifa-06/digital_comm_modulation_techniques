clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
rng(1);

% Load saved T3.9 coded simulation curves (results.bpsk, results.qam16)
load('results_p3.mat', 'results');

% =========================================================================
% Uncoded OFDM Reference Sweeps (T3.5 Flat & T3.6 Freq-Selective)
% =========================================================================
N = 256; L = 16; Eb = 1; maxBits = 3e7; M = 2000;

% BPSK uncoded (0:2:16 dB)
snrB = results.bpsk.snr;
bpsk_unc_flat = zeros(size(snrB));
bpsk_unc_fs   = zeros(size(snrB));
for k = 1:length(snrB)
    EbNo_dB = snrB(k);
    
    % Flat uncoded (400 block errors for clean final plot)
    nErr = 0; nBlkErr = 0; nBits = 0;
    while nBlkErr < 400 && nBits < maxBits
        bits = randi([0 1], 1, N * M);
        tx = ofdm_tx(bits, 'bpsk', Eb, N, L);
        [rx_f, Hmat] = ofdm_flat_channel(tx, N, L);
        [rxBits, ~] = ofdm_rx_eq(add_awgn(rx_f, Eb, EbNo_dB), Hmat, 'bpsk', Eb, N, L);
        em = (bits ~= rxBits);
        nErr = nErr + sum(em);
        nBlkErr = nBlkErr + sum(any(reshape(em, N, M), 1));
        nBits = nBits + N * M;
    end
    bpsk_unc_flat(k) = nErr / nBits;
    
    % Freq-selective uncoded
    nErr = 0; nBits = 0;
    while nErr < 200 && nBits < maxBits
        bits = randi([0 1], 1, N * M);
        X = reshape(map_bits(bits, 'bpsk', Eb), N, M);
        [Y, Hmat] = ofdm_freq_channel(X, Eb, EbNo_dB);
        Z = Y ./ Hmat;
        rxBits = demap_symbols(Z(:).', 'bpsk', Eb);
        nErr = nErr + sum(bits ~= rxBits);
        nBits = nBits + N * M;
    end
    bpsk_unc_fs(k) = nErr / nBits;
end

% 16-QAM uncoded (0:2:20 dB)
snrQ = results.qam16.snr;
qam_unc_flat = zeros(size(snrQ));
qam_unc_fs   = zeros(size(snrQ));
for k = 1:length(snrQ)
    EbNo_dB = snrQ(k);
    
    % Flat uncoded (400 block errors)
    nErr = 0; nBlkErr = 0; nBits = 0;
    while nBlkErr < 400 && nBits < maxBits
        bits = randi([0 1], 1, 4 * N * M);
        tx = ofdm_tx(bits, 'qam16', Eb, N, L);
        [rx_f, Hmat] = ofdm_flat_channel(tx, N, L);
        [rxBits, ~] = ofdm_rx_eq(add_awgn(rx_f, Eb, EbNo_dB), Hmat, 'qam16', Eb, N, L);
        em = (bits ~= rxBits);
        nErr = nErr + sum(em);
        nBlkErr = nBlkErr + sum(any(reshape(em, 4 * N, M), 1));
        nBits = nBits + 4 * N * M;
    end
    qam_unc_flat(k) = nErr / nBits;
    
    % Freq-selective uncoded
    nErr = 0; nBits = 0;
    while nErr < 200 && nBits < maxBits
        bits = randi([0 1], 1, 4 * N * M);
        X = reshape(map_bits(bits, 'qam16', Eb), N, M);
        [Y, Hmat] = ofdm_freq_channel(X, Eb, EbNo_dB);
        Z = Y ./ Hmat;
        rxBits = demap_symbols(Z(:).', 'qam16', Eb);
        nErr = nErr + sum(bits ~= rxBits);
        nBits = nBits + 4 * N * M;
    end
    qam_unc_fs(k) = nErr / nBits;
end

% =========================================================================
% Figure 1: OFDM BPSK (4 Core Curves + Supplementary Hard-Majority Curves)
% =========================================================================
snrFineB = 0:0.2:16;
gFineB = 10.^(snrFineB / 10);
[thB_flat_soft, thB_flat_hard, thB_fs_hard, thB_fs_soft] = p3_theory_coded(snrFineB, 'bpsk');
thB_awgn = q_func(sqrt(2 * gFineB));

colors = lines(4);
figure(1);
semilogy(snrB, bpsk_unc_flat, 'o', 'Color', [0.2 0.2 0.2], 'MarkerFaceColor', 'none', 'MarkerSize', 7, 'LineWidth', 1.3); hold on;
semilogy(snrB, bpsk_unc_fs,   's', 'Color', [0.2 0.2 0.2], 'MarkerFaceColor', [0.2 0.2 0.2], 'MarkerSize', 6, 'LineWidth', 1.3);
semilogy(snrB, results.bpsk.flat_soft, '^', 'Color', colors(1, :), 'MarkerFaceColor', colors(1, :), 'MarkerSize', 6, 'LineWidth', 1.3);
semilogy(snrFineB, thB_flat_soft, '-', 'Color', colors(1, :), 'LineWidth', 1.5);

% Coded FS Soft MRC (Primary Coded Receiver) + Hollow 80-error Marker at 16 dB
semilogy(snrB, results.bpsk.fs_soft, 'd', 'Color', colors(4, :), 'MarkerFaceColor', colors(4, :), 'MarkerSize', 7, 'LineWidth', 1.5);
semilogy(snrFineB, thB_fs_soft, '-', 'Color', colors(4, :), 'LineWidth', 1.6);

ber_16dB_80err = 80 / 3.0e7;
semilogy(16, ber_16dB_80err, 'd', 'Color', colors(4, :), 'MarkerFaceColor', 'none', 'MarkerSize', 8, 'LineWidth', 1.5);
text(15.65, ber_16dB_80err, '80 errors', 'Color', colors(4, :), 'FontSize', 9, 'HorizontalAlignment', 'right');

% Supplementary Hard-Majority Curves (Dashed)
semilogy(snrB, results.bpsk.flat_hard, 'v', 'Color', colors(2, :), 'MarkerSize', 6, 'LineWidth', 1.2);
semilogy(snrFineB, thB_flat_hard, '--', 'Color', colors(2, :), 'LineWidth', 1.3);
semilogy(snrB, results.bpsk.fs_hard, 'p', 'Color', colors(3, :), 'MarkerSize', 7, 'LineWidth', 1.2);
semilogy(snrFineB, thB_fs_hard, '--', 'Color', colors(3, :), 'LineWidth', 1.3);

% AWGN Reference
semilogy(snrFineB, thB_awgn, 'k:', 'LineWidth', 1.3);

grid on;
ylim([1e-6 1]);
xlim([0 16]);
xlabel('E_b/N_0 (dB) [Information Bit]');
ylabel('Bit Error Rate (BER)');
title('OFDM BPSK: Uncoded vs. Rate-1/5 Repetition + Interleaving');
legend('Uncoded Flat (Sim)', 'Uncoded Freq-Sel (Sim)', ...
       'Coded Flat Soft MRC (Sim)', 'Uncoded / Flat Soft Theory', ...
       'Coded Freq-Sel Soft MRC (Sim)', 'Freq-Sel Soft MRC Theory', ...
       'Coded Freq-Sel Soft (80 errors)', ...
       'Coded Flat Hard (Sim)', 'Flat Hard Theory (Supp.)', ...
       'Coded Freq-Sel Hard (Sim)', 'Freq-Sel Hard Theory (Supp.)', ...
       'BPSK AWGN Theory (Ref)', 'Location', 'southwest');

% =========================================================================
% Figure 2: OFDM 16-QAM (4 Core Curves with 3-Term Gray Theory Lines)
% =========================================================================
snrFineQ = 0:0.2:20;
gFineQ = 10.^(snrFineQ / 10);
[~, thQ_flat_hard, thQ_fs_hard, ~] = p3_theory_coded(snrFineQ, 'qam16');
thQ_uncoded = 0.5 * ( 0.75 * (1 - sqrt((0.4 * gFineQ) ./ (1 + 0.4 * gFineQ))) ...
                    + 0.50 * (1 - sqrt((3.6 * gFineQ) ./ (1 + 3.6 * gFineQ))) ...
                    - 0.25 * (1 - sqrt((10.0 * gFineQ) ./ (1 + 10.0 * gFineQ))) );

figure(2);
semilogy(snrQ, qam_unc_flat, 'o', 'Color', [0.2 0.2 0.2], 'MarkerFaceColor', 'none', 'MarkerSize', 7, 'LineWidth', 1.3); hold on;
semilogy(snrQ, qam_unc_fs,   's', 'Color', [0.2 0.2 0.2], 'MarkerFaceColor', [0.2 0.2 0.2], 'MarkerSize', 6, 'LineWidth', 1.3);
semilogy(snrFineQ, thQ_uncoded, '-', 'Color', [0.2 0.2 0.2], 'LineWidth', 1.5);

semilogy(snrQ, results.qam16.flat_hard, '^', 'Color', colors(2, :), 'MarkerFaceColor', colors(2, :), 'MarkerSize', 6, 'LineWidth', 1.4);
semilogy(snrFineQ, thQ_flat_hard, '-', 'Color', colors(2, :), 'LineWidth', 1.5);

semilogy(snrQ, results.qam16.fs_hard, 'd', 'Color', colors(3, :), 'MarkerFaceColor', colors(3, :), 'MarkerSize', 6, 'LineWidth', 1.4);
semilogy(snrFineQ, thQ_fs_hard, '-', 'Color', colors(3, :), 'LineWidth', 1.5);

grid on;
ylim([1e-5 1]);
xlim([0 20]);
xlabel('E_b/N_0 (dB) [Information Bit]');
ylabel('Bit Error Rate (BER)');
title('OFDM 16-QAM: Uncoded vs. Rate-1/5 Repetition + Interleaving (Hard Majority)');
legend('Uncoded Flat (Sim)', 'Uncoded Freq-Sel (Sim)', 'Uncoded 3-Term Gray Theory', ...
       'Coded Flat Hard (Sim)', 'Flat Hard Indep-Copy Approx', ...
       'Coded Freq-Sel Hard (Sim)', 'Freq-Sel Hard Indep-Copy Approx', ...
       'Location', 'southwest');