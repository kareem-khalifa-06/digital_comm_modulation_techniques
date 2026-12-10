clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
rng(1);
tic

% =========================================================================
% Predictions Before Running (BCH(255,131,t=18) Hard-Decision BPSK over AWGN):
%
% 1) Sweep range selection (from bch_ber_theory):
%    - Sweeping Eb/N0 = 2.0:0.5:5.0 dB spans Pw from ~0.58 at 2.0 dB down to
%      ~7.0e-5 at 5.0 dB (decoded BER from ~4.8e-2 down to ~5.3e-6).
%
% 2) Key theoretical milestones (computed via fzero):
%    - Eb/N0 where word error probability Pw = 1e-2: ~3.75 dB.
%    - Highest SNR point (5.0 dB): theory Pw ≈ 7.0e-5, BER ≈ 5.3e-6;
%      collecting 100 failed codewords requires ~100 / 7.0e-5 ≈ 1.43e6
%      codewords, so setting maxWords = 2e5 (26.2M message bits) cleanly caps
%      5.0 dB at ~14 word errors (plotted as a hollow marker) while points
%      2.0:0.5:4.5 dB all reach >= 100 word errors well under cap.
%    - Horizontal coding gain over uncoded BPSK at BER = 1e-5:
%      BCH(255,131) reaches BER = 1e-5 at ~4.84 dB vs. 9.59 dB uncoded ->
%      a massive coding gain of ~4.75 dB!
% =========================================================================

EbInfo = 1;
Ebc = (131 / 255) * EbInfo;

snr_pw1e2  = fzero(@(s) get_pw(s) - 1e-2, 3.8);
snr_ber1e5 = fzero(@(s) bch_ber_theory(q_func(sqrt(2*(131/255)*10^(s/10))), 255, 18) - 1e-5, 4.8);
snr_unc1e5 = fzero(@(s) q_func(sqrt(2 * 10^(s/10))) - 1e-5, 9.6);
gain_1e5   = snr_unc1e5 - snr_ber1e5;

fprintf('BCH(255,131) BPSK Theory Milestones:\n');
fprintf('  Pw = 1e-2 at Eb/N0 = %.2f dB\n', snr_pw1e2);
fprintf('  BER = 1e-5 at Eb/N0 = %.2f dB (Uncoded = %.2f dB -> Coding Gain = %.2f dB)\n\n', ...
        snr_ber1e5, snr_unc1e5, gain_1e5);

snrVec = 2.0:0.5:5.0;
numPts = length(snrVec);
wordsPerBatch = 2000;
maxWords = 2e5;   % 200,000 codewords = 26,200,000 message bits max per point

p_vec = q_func(sqrt(2 * (131 / 255) * 10.^(snrVec / 10)));
[ber_th, pw_th] = bch_ber_theory(p_vec, 255, 18);

ber_sim = nan(1, numPts);
ber_cap = nan(1, numPts);
cap_werrs = zeros(1, numPts);

fprintf('Eb/N0 | nWordErr |  nWords  |   Sim BER    | Theory BER   | Sim / Th |  Meas Pw   | Theory Pw  | Status\n');
fprintf('-----------------------------------------------------------------------------------------------------------\n');

for idx = 1:numPts
    EbNo_dB = snrVec(idx);
    nWordErr = 0;
    nBitErr  = 0;
    nWordsTot = 0;
    
    while nWordErr < 100 && nWordsTot < maxWords
        M_tx = randi([0 1], wordsPerBatch, 131);
        C_tx = bch255131_codec('encode', M_tx);
        
        tx = bpsk_mapper(reshape(C_tx.', 1, []), Ebc);
        rx = add_awgn(tx, EbInfo, EbNo_dB);
        R_rx = reshape(bpsk_demapper(rx), 255, []).';
        
        [M_rx, ~] = bch255131_codec('decode', R_rx);
        
        errMat = (M_tx ~= M_rx);
        nWordErr  = nWordErr + sum(any(errMat, 2));
        nBitErr   = nBitErr + sum(errMat(:));
        nWordsTot = nWordsTot + wordsPerBatch;
    end
    
    meas_pw = nWordErr / nWordsTot;
    if nWordErr >= 100
        ber_sim(idx) = nBitErr / (nWordsTot * 131);
        statusStr = 'OK (>=100 word errs)';
    else
        ber_cap(idx) = nBitErr / (nWordsTot * 131);
        cap_werrs(idx) = nWordErr;
        statusStr = sprintf('CAP (%d word errs)', nWordErr);
    end
    
    dispBer = max(ber_sim(idx), ber_cap(idx), 'omitnan');
    fprintf(' %4.1f | %8d | %8d |  %.4e  |  %.4e  |  %.4f  | %.4e | %.4e | %s\n', ...
            EbNo_dB, nWordErr, nWordsTot, dispBer, ber_th(idx), dispBer / ber_th(idx), ...
            meas_pw, pw_th(idx), statusStr);
end
fprintf('\n');

% Save BPSK+BCH results for T4.6 comparison
results_bch.bpsk = struct('snr', snrVec, 'ber_sim', ber_sim, 'ber_cap', ber_cap, ...
                          'cap_werrs', cap_werrs, 'ber_th', ber_th, 'pw_th', pw_th, ...
                          'gain_1e5', gain_1e5, 'snr_1e5', snr_ber1e5);
save('results_bch.mat', 'results_bch');

% -------------------------------------------------------------------------
% Light-Theme Plot: BCH(255,131) + BPSK vs. Uncoded BPSK
% -------------------------------------------------------------------------
snrFine = 0:0.1:10;
p_fine = q_func(sqrt(2 * (131 / 255) * 10.^(snrFine / 10)));
[ber_th_fine, ~] = bch_ber_theory(p_fine, 255, 18);
ber_unc_fine = q_func(sqrt(2 * 10.^(snrFine / 10)));

colors = lines(2);
fig = figure(1);
theme(fig, 'light');

semilogy(snrVec, ber_sim, 'o', 'Color', colors(1, :), 'MarkerFaceColor', colors(1, :), ...
         'LineWidth', 1.5, 'MarkerSize', 6);
hold on;
semilogy(snrFine, ber_th_fine, '-', 'Color', colors(1, :), 'LineWidth', 1.6);
semilogy(snrFine, ber_unc_fine, 'k--', 'LineWidth', 1.5);

capIdx = find(~isnan(ber_cap) & ber_cap > 0);
for ci = capIdx
    semilogy(snrVec(ci), ber_cap(ci), 'o', 'Color', colors(1, :), ...
             'MarkerFaceColor', 'none', 'LineWidth', 1.5, 'MarkerSize', 7);
    text(snrVec(ci) - 0.25, ber_cap(ci), sprintf('%d word errs', cap_werrs(ci)), ...
         'Color', colors(1, :), 'FontSize', 9, 'HorizontalAlignment', 'right');
end

grid on;
ylim([1e-6 1]);
xlim([0 10]);
xlabel('E_b/N_0 (dB) [Information Bit]');
ylabel('Bit Error Rate (BER)');
title('BCH(255,131, t=18) Hard-Decision BPSK over AWGN');
legend('BCH(255,131) Sim (>=100 word errs)', 'BCH(255,131) Bounded-Dist Theory', ...
       'Uncoded BPSK Theory', 'BCH(255,131) Cap (<100 word errs)', ...
       'Location', 'southwest');

toc

function pw = get_pw(snr_dB)
[~, pw] = bch_ber_theory(q_func(sqrt(2 * (131 / 255) * 10^(snr_dB / 10))), 255, 18);
end