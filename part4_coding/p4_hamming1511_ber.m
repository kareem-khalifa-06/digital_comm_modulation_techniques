clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
rng(1);
tic

% =========================================================================
% Predictions Before Running (Hamming(15,11) Hard-Decision BPSK over AWGN):
%
% 1) Crossover Eb/N0 relative to Hamming(7,4)'s 5.85 dB:
%    - Hamming(15,11) has rate R = 11/15 = 0.7333, so its per-coded-bit energy
%      split is Ebc = (11/15)*Eb (-1.35 dB), 1.08 dB smaller than Hamming(7,4)'s
%      -2.43 dB penalty. Because the horizontal energy loss is much smaller
%      while the slope still steepens to O(p^2), Hamming(15,11) crosses below
%      uncoded BPSK earlier at 4.14 dB (BER = 1.13e-2) and delivers 1.15 dB
%      coding gain at BER = 1e-5 (8.43 dB vs. 9.59 dB uncoded).
%
% 2) Stopping rule & high-SNR convergence (maxBits = 3e8, 100 word errors):
%    - Using a 100-word-error stopping rule avoids clustering variance, and
%      increasing maxBits to 3e8 lets 9 dB (theory BER = 2.16e-6, Pw = 1.08e-5)
%      converge cleanly (~1.0e8 bits for 100 word errors), while 10 dB
%      (theory BER = 8.64e-8, Pw = 4.32e-7) collects ~11-12 word errors at the
%      3e8-bit cap and is displayed inside ylim([1e-7 1]) as a hollow marker.
% =========================================================================

% -------------------------------------------------------------------------
% Step 0: Gate Checks & Optional Communications Toolbox Cross-Check
% -------------------------------------------------------------------------
EbInfo = 1;
Ebc = (11 / 15) * EbInfo;

M0 = randi([0 1], 10000, 11);
C0 = hamming1511_encode(M0);
assert(isequal(hamming1511_decode(C0), M0), 'Noiseless (15,11) gate failed!');

if exist('encode', 'file') == 2
    M_tb = randi([0 1], 50000, 11);
    C_tb = encode(M_tb(:), 15, 11, 'hamming/binary').';
    tx_tb = bpsk_mapper(C_tb, Ebc);
    rx_tb = add_awgn(tx_tb, EbInfo, 6);
    dec_tb = decode(bpsk_demapper(rx_tb).', 15, 11, 'hamming/binary').';
    fprintf('Toolbox encode/decode cross-check @ 6 dB: Toolbox BER = %.4e | Theory = %.4e\n\n', ...
            mean(M_tb(:) ~= dec_tb(:)), hamming_ber_theory(6, 15, 11, @hamming1511_decode));
else
    fprintf('Communications Toolbox not installed — using custom vectorized Hamming(15,11) codec.\n\n');
end

% -------------------------------------------------------------------------
% Exact Crossover & Coding Gain at BER = 1e-5 via fzero
% -------------------------------------------------------------------------
cross15_dB  = fzero(@(s) hamming_ber_theory(s, 15, 11, @hamming1511_decode) - q_func(sqrt(2 * 10^(s/10))), 4.14);
cross15_ber = q_func(sqrt(2 * 10^(cross15_dB / 10)));

snr_unc_1e5   = fzero(@(s) q_func(sqrt(2 * 10^(s/10))) - 1e-5, 9.6);
snr_cod15_1e5 = fzero(@(s) hamming_ber_theory(s, 15, 11, @hamming1511_decode) - 1e-5, 8.4);
gain15_1e5_dB = snr_unc_1e5 - snr_cod15_1e5;

fprintf('Exact Hamming(15,11) Theory Milestones:\n');
fprintf('  Crossover Eb/N0      = %.2f dB (BER = %.4e)\n', cross15_dB, cross15_ber);
fprintf('  Uncoded @ BER = 1e-5 = %.2f dB | Coded (15,11) @ 1e-5 = %.2f dB | Gain = %.2f dB\n\n', ...
        snr_unc_1e5, snr_cod15_1e5, gain15_1e5_dB);

% -------------------------------------------------------------------------
% Step 1: Monte Carlo BER Sweep over AWGN (0:1:10 dB, 100-Word-Error Rule)
% -------------------------------------------------------------------------
Nb_msgs = 4e5;               % 4e5 messages = 4.4e6 message bits per batch
bitsPerBatch = 11 * Nb_msgs;
maxBits = 3e8;               % Cap = 3e8 message bits (~68 batches max)

snrVec = 0:1:10;
numPts = length(snrVec);

[ber15_th, ~, ~] = hamming_ber_theory(snrVec, 15, 11, @hamming1511_decode);
[ber7_th,  ~, ~] = hamming_ber_theory(snrVec, 7, 4, @hamming74_decode);
ber_unc_th = q_func(sqrt(2 * 10.^(snrVec / 10)));

ber_sim = nan(1, numPts);
ber_cap = nan(1, numPts);
cap_werrs = zeros(1, numPts);

fprintf('Eb/N0 | nWordErr |  nBitErr  |  nMsgBits  |   Sim BER    | (15,11) Th   | (7,4) Th     | Uncoded BPSK | Status\n');
fprintf('--------------------------------------------------------------------------------------------------------------------\n');

for idx = 1:numPts
    EbNo_dB = snrVec(idx);
    nWordErr = 0;
    nBitErr  = 0;
    nBitsTot = 0;
    
    while nWordErr < 100 && nBitsTot < maxBits
        M_tx = randi([0 1], Nb_msgs, 11);
        C_tx = hamming1511_encode(M_tx);
        
        tx = bpsk_mapper(reshape(C_tx.', 1, []), Ebc);
        rx = add_awgn(tx, EbInfo, EbNo_dB);
        M_rx = hamming1511_decode(reshape(bpsk_demapper(rx), 15, []).');
        
        errMat = (M_tx ~= M_rx);
        nWordErr = nWordErr + sum(any(errMat, 2));
        nBitErr  = nBitErr + sum(errMat(:));
        nBitsTot = nBitsTot + bitsPerBatch;
    end
    
    if nWordErr >= 100
        ber_sim(idx) = nBitErr / nBitsTot;
        statusStr = 'OK (>=100 word errs)';
    else
        ber_cap(idx) = nBitErr / nBitsTot;
        cap_werrs(idx) = nWordErr;
        statusStr = sprintf('CAP (%d word errs)', nWordErr);
    end
    
    dispBer = max(ber_sim(idx), ber_cap(idx), 'omitnan');
    fprintf(' %4.1f | %8d | %9d | %10d |  %.4e  |  %.4e  |  %.4e  |  %.4e  | %s\n', ...
            EbNo_dB, nWordErr, nBitErr, nBitsTot, dispBer, ber15_th(idx), ber7_th(idx), ber_unc_th(idx), statusStr);
end
fprintf('\n');

% -------------------------------------------------------------------------
% Step 2: Light-Theme Plot (Uncoded, (7,4) Exact, (15,11) Exact & Sim)
% -------------------------------------------------------------------------
snrFine = 0:0.1:10;
[th15_fine, ~, ~] = hamming_ber_theory(snrFine, 15, 11, @hamming1511_decode);
[th7_fine,  ~, ~] = hamming_ber_theory(snrFine, 7, 4, @hamming74_decode);
th_unc_fine = q_func(sqrt(2 * 10.^(snrFine / 10)));

colors = lines(2);
fig = figure(1);
theme(fig, 'light');

semilogy(snrVec, ber_sim, 'o', 'Color', colors(1, :), 'MarkerFaceColor', colors(1, :), ...
         'LineWidth', 1.5, 'MarkerSize', 6);
hold on;
semilogy(snrFine, th15_fine, '-', 'Color', colors(1, :), 'LineWidth', 1.6);
semilogy(snrFine, th7_fine, '-.', 'Color', colors(2, :), 'LineWidth', 1.5);
semilogy(snrFine, th_unc_fine, 'k--', 'LineWidth', 1.5);

capIdx = find(~isnan(ber_cap) & ber_cap > 0);
for ci = capIdx
    semilogy(snrVec(ci), ber_cap(ci), 'o', 'Color', colors(1, :), ...
             'MarkerFaceColor', 'none', 'LineWidth', 1.5, 'MarkerSize', 7);
    text(snrVec(ci) - 0.25, ber_cap(ci), sprintf('%d word errs', cap_werrs(ci)), ...
         'Color', colors(1, :), 'FontSize', 9, 'HorizontalAlignment', 'right');
end

grid on;
ylim([1e-7 1]);
xlim([0 10]);
xlabel('E_b/N_0 (dB) [Information Bit]');
ylabel('Bit Error Rate (BER)');
title('Hamming(15,11) vs. Hamming(7,4) Hard-Decision BPSK over AWGN');
legend('Hamming(15,11) Sim (>=100 word errs)', 'Hamming(15,11) Exact Theory', ...
       'Hamming(7,4) Exact Theory', 'Uncoded BPSK Theory', ...
       'Hamming(15,11) Cap (<100 word errs)', 'Location', 'southwest');

toc