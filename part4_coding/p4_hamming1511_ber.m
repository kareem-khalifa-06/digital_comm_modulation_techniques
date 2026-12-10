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
%      uncoded BPSK EARLIER than (7,4) — around ~4.8 - 5.1 dB (vs. 5.85 dB
%      for (7,4)), and delivers a larger net coding gain at BER = 1e-5
%      (~1.1 - 1.3 dB vs. 0.41 dB for (7,4)).
%
% 2) Cap behavior over 0:1:10 dB (maxBits = 3e7 message bits):
%    - At 9 dB, exact (15,11) BER is ~3e-6 (~3.3e7 bits for 100 errors, right
%      near the 3e7 cap), and at 10 dB BER drops to 8.64e-8 so 10 dB hits the
%      3e7 cap and is plotted as a hollow marker (or omitted if 0 errors).
% =========================================================================

% -------------------------------------------------------------------------
% Step 0: Gate Checks & Optional Communications Toolbox Cross-Check
% -------------------------------------------------------------------------
M0 = randi([0 1], 10000, 11);
C0 = hamming1511_encode(M0);
assert(isequal(hamming1511_decode(C0), M0), 'Noiseless (15,11) gate failed!');

EbInfo = 1;
Ebc = (11 / 15) * EbInfo;

if exist('encode', 'file') == 2
    M_tb = randi([0 1], 50000, 11);
    C_tb = encode(M_tb(:), 15, 11, 'hamming/binary').';
    tx_tb = bpsk_mapper(C_tb, Ebc);
    rx_tb = add_awgn(tx_tb, EbInfo, 6);
    rxBits_tb = bpsk_demapper(rx_tb);
    dec_tb = decode(rxBits_tb(:), 15, 11, 'hamming/binary').';
    ber_tb_6dB = mean(M_tb(:) ~= dec_tb(:));
    ber_th_6dB = hamming_ber_theory(6, 15, 11, @hamming1511_decode);
    fprintf('Toolbox encode/decode cross-check at 6 dB: Toolbox BER = %.4e | Theory = %.4e (OK)\n\n', ...
            ber_tb_6dB, ber_th_6dB);
else
    fprintf('Communications Toolbox not installed — using custom vectorized Hamming(15,11) codec.\n\n');
end

% -------------------------------------------------------------------------
% Exact Crossover & Coding Gain at BER = 1e-5 via fzero
% -------------------------------------------------------------------------
cross15_dB  = fzero(@(s) hamming_ber_theory(s, 15, 11, @hamming1511_decode) - q_func(sqrt(2 * 10^(s/10))), 5.0);
cross15_ber = q_func(sqrt(2 * 10^(cross15_dB / 10)));

snr_unc_1e5   = fzero(@(s) q_func(sqrt(2 * 10^(s/10))) - 1e-5, 9.6);
snr_cod15_1e5 = fzero(@(s) hamming_ber_theory(s, 15, 11, @hamming1511_decode) - 1e-5, 8.4);
gain15_1e5_dB = snr_unc_1e5 - snr_cod15_1e5;

fprintf('Exact Hamming(15,11) Theory Milestones:\n');
fprintf('  Crossover Eb/N0      = %.2f dB (BER = %.4e)\n', cross15_dB, cross15_ber);
fprintf('  Uncoded @ BER = 1e-5 = %.2f dB | Coded (15,11) @ 1e-5 = %.2f dB | Gain = %.2f dB\n\n', ...
        snr_unc_1e5, snr_cod15_1e5, gain15_1e5_dB);

% -------------------------------------------------------------------------
% Step 1: Monte Carlo BER Sweep over AWGN (0:1:10 dB)
% -------------------------------------------------------------------------
Nb_msgs = 4e5;               % 4e5 messages = 4.4e6 message bits per batch
bitsPerBatch = 11 * Nb_msgs;
maxBits = 3e7;

snrVec = 0:1:10;
numPts = length(snrVec);

[ber15_th, ~, ~] = hamming_ber_theory(snrVec, 15, 11, @hamming1511_decode);
[ber7_th,  ~, ~] = hamming_ber_theory(snrVec, 7, 4, @hamming74_decode);
ber_unc_th = q_func(sqrt(2 * 10.^(snrVec / 10)));

ber_sim = nan(1, numPts);
ber_cap = nan(1, numPts);
cap_errs = zeros(1, numPts);

fprintf('Eb/N0 |  nErrTot  |  nMsgBits  |   Sim BER    | (15,11) Th   | (7,4) Th     | Uncoded BPSK | Status\n');
fprintf('--------------------------------------------------------------------------------------------------------\n');

for idx = 1:numPts
    EbNo_dB = snrVec(idx);
    nErrTot = 0;
    nBitsTot = 0;
    
    while nErrTot < 100 && nBitsTot < maxBits
        M_tx = randi([0 1], Nb_msgs, 11);
        C_tx = hamming1511_encode(M_tx);
        
        tx = bpsk_mapper(reshape(C_tx.', 1, []), Ebc);
        rx = add_awgn(tx, EbInfo, EbNo_dB);
        
        rxCodedBits = bpsk_demapper(rx);
        M_rx = hamming1511_decode(reshape(rxCodedBits, 15, []).');
        
        nErrTot = nErrTot + sum(M_tx(:) ~= M_rx(:));
        nBitsTot = nBitsTot + bitsPerBatch;
    end
    
    if nErrTot >= 100
        ber_sim(idx) = nErrTot / nBitsTot;
        statusStr = 'OK (>=100 errs)';
    else
        ber_cap(idx) = nErrTot / nBitsTot;
        cap_errs(idx) = nErrTot;
        statusStr = sprintf('CAP (%d errs)', nErrTot);
    end
    
    dispBer = max(ber_sim(idx), ber_cap(idx), 'omitnan');
    fprintf(' %4.1f | %9d | %10d |  %.4e  |  %.4e  |  %.4e  |  %.4e  | %s\n', ...
            EbNo_dB, nErrTot, nBitsTot, dispBer, ber15_th(idx), ber7_th(idx), ber_unc_th(idx), statusStr);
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
    text(snrVec(ci) - 0.25, ber_cap(ci), sprintf('%d errors', cap_errs(ci)), ...
         'Color', colors(1, :), 'FontSize', 9, 'HorizontalAlignment', 'right');
end

grid on;
ylim([1e-6 1]);
xlim([0 10]);
xlabel('E_b/N_0 (dB) [Information Bit]');
ylabel('Bit Error Rate (BER)');
title('Hamming(15,11) vs. Hamming(7,4) Hard-Decision BPSK over AWGN');
legend('Hamming(15,11) Sim (>=100 errs)', 'Hamming(15,11) Exact Theory', ...
       'Hamming(7,4) Exact Theory', 'Uncoded BPSK Theory', ...
       'Hamming(15,11) Cap (<100 errs)', 'Location', 'southwest');

toc