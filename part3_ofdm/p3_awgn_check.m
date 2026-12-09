clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
rng(1);
tic

% =========================================================================
% Predictions Before Running (N = 256 subcarriers, L = 16 CP, M = 2000 OFDM
% symbols/batch, Eb = 1, Eb/N0 = 0:1:10 dB):
%
% 1) Whether OFDM BER matches single-carrier BER exactly, and why:
%    Yes — OFDM BER matches single-carrier AWGN BER exactly for both BPSK and
%    16-QAM. Because ofdm_mod applies unitary sqrt(N)*ifft and ofdm_demod applies
%    unitary fft/sqrt(N), white complex Gaussian noise of variance N0 per time-domain
%    sample transforms into independent, identically distributed white Gaussian
%    noise of variance N0 per subcarrier, while subcarrier orthogonality prevents
%    any inter-carrier interference. Discarding the L = 16 CP samples simply
%    removes redundant guard samples without altering the per-subcarrier Es/N0.
%
% 2) Size of offset if CP energy had been counted in Eb:
%    Counting the 16 CP samples in Eb reduces the useful energy per information
%    bit by a factor of N / (N + L) = 256 / 272, shifting every BER curve to the
%    right by 10 * log10(272 / 256) = +0.2633 dB (~0.26 dB).
%
% 3) Whether 16-QAM needs the 4-times-larger batch (2,048,000 bits vs. 512,000 bits)
%    to get the same error counts as BPSK:
%    No — at any given Eb/N0 in [0, 10] dB, 16-QAM has a HIGHER BER than BPSK
%    (due to its ~3.7-4.0 dB Euclidean distance penalty), so even an equal-bit
%    batch would already yield MORE errors for 16-QAM than for BPSK. Because we
%    fix M = 2000 OFDM symbols per batch (giving 4x as many bits for 16-QAM),
%    16-QAM accumulates even more errors per batch (~3,580 errors in 1 batch at
%    10 dB vs. ~2 errors/batch for BPSK) and finishes every SNR point in 1 batch.
% =========================================================================

N = 256;          % Subcarriers per OFDM symbol
L = 16;           % Cyclic prefix length
M = 2000;         % OFDM symbols per batch
Eb = 1;
maxBits = 3e7;
EbNo_dB_vec = 0:1:10;
numPts = length(EbNo_dB_vec);

schemes = {'bpsk', 'qam16'};
numSchemes = length(schemes);

ber_ofdm_sim   = zeros(numSchemes, numPts);
ber_sc_theory  = zeros(numSchemes, numPts);
nErr_mat       = zeros(numSchemes, numPts);
nBits_mat      = zeros(numSchemes, numPts);

fprintf('Scheme | Eb/N0 (dB) |  nErrTot  |  nBitsTot  | OFDM Sim BER | SC Theory BER\n');
fprintf('---------------------------------------------------------------------------\n');

for s = 1:numSchemes
    scheme = schemes{s};
    k_bits = bits_per_symbol(scheme);
    Nb = N * k_bits * M;   % Bits per batch (512,000 for BPSK; 2,048,000 for 16-QAM)
    
    for idx = 1:numPts
        EbNo_dB = EbNo_dB_vec(idx);
        g = 10^(EbNo_dB / 10);
        
        nErrTot = 0;
        nBitsTot = 0;
        
        while nErrTot < 100 && nBitsTot < maxBits
            bits = randi([0 1], 1, Nb);
            tx = ofdm_tx(bits, scheme, Eb, N, L);
            rx = add_awgn(tx, Eb, EbNo_dB);
            rxBits = ofdm_rx_awgn(rx, scheme, Eb, N, L);
            
            [e, ~] = count_errors(bits, rxBits);
            nErrTot = nErrTot + e;
            nBitsTot = nBitsTot + Nb;
        end
        
        nErr_mat(s, idx) = nErrTot;
        nBits_mat(s, idx) = nBitsTot;
        ber_ofdm_sim(s, idx) = nErrTot / nBitsTot;
        
        if strcmp(scheme, 'bpsk')
            ber_sc_theory(s, idx) = q_func(sqrt(2 * g));
        else
            ber_sc_theory(s, idx) = 0.75 * q_func(sqrt(0.8 * g));
        end
        
        fprintf('%-6s |    %4.1f    | %9d | %10d |  %.4e  |  %.4e\n', ...
                upper(scheme), EbNo_dB, nErrTot, nBitsTot, ber_ofdm_sim(s, idx), ber_sc_theory(s, idx));
    end
    fprintf('---------------------------------------------------------------------------\n');
end

ber_ofdm_sim(ber_ofdm_sim == 0) = NaN;

% Smooth single-carrier AWGN theory curves on finer axis
EbNo_dB_fine = 0:0.1:10;
g_fine = 10.^(EbNo_dB_fine / 10);
th_bpsk_fine  = q_func(sqrt(2 * g_fine));
th_qam16_fine = 0.75 * q_func(sqrt(0.8 * g_fine));

colors = lines(2);
figure(1);
semilogy(EbNo_dB_vec, ber_ofdm_sim(1, :), 'o', 'Color', colors(1, :), ...
         'LineWidth', 1.5, 'MarkerSize', 7);
hold on;
semilogy(EbNo_dB_fine, th_bpsk_fine, '-', 'Color', colors(1, :), 'LineWidth', 1.5);

semilogy(EbNo_dB_vec, ber_ofdm_sim(2, :), 'd', 'Color', colors(2, :), ...
         'LineWidth', 1.5, 'MarkerSize', 7);
semilogy(EbNo_dB_fine, th_qam16_fine, '-', 'Color', colors(2, :), 'LineWidth', 1.5);

grid on;
ylim([1e-6 1]);
xlim([0 10]);
xlabel('E_b/N_0 (dB)');
ylabel('Bit Error Rate (BER)');
title('OFDM (N = 256, L = 16) over AWGN vs. Single-Carrier Theory');
legend('OFDM BPSK (Sim)', 'Single-Carrier BPSK Theory', ...
       'OFDM 16-QAM (Sim)', 'Single-Carrier 16-QAM Approx', ...
       'Location', 'southwest');

toc