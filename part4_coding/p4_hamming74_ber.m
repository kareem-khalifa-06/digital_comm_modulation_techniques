clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
rng(1);
tic

% =========================================================================
% Quick 2x7 Row-Major Flattening & Un-Flattening Check:
%   Verifies that reshape(C.', 1, []) places row 1 in elements 1..7 and
%   row 2 in elements 8..14, and reshape(tx, 7, []).' recovers C identically.
% =========================================================================
C_demo = [1 2 3 4 5 6 7; 8 9 10 11 12 13 14];
tx_demo = reshape(C_demo.', 1, []);
assert(isequal(tx_demo(1:7), 1:7) && isequal(reshape(tx_demo, 7, []).', C_demo), ...
       'Row-major flatten/unflatten check failed!');

% =========================================================================
% Predictions Before Running (Hamming(7,4) Hard-Decision BPSK over AWGN):
%
% 1) Simulated BER at Eb/N0 = 4 dB and 8 dB (from T4.2 exact enumeration):
%    - At 4 dB: ~1.604e-2 (uncoded BPSK is 1.250e-2, so coded is still worse).
%    - At 8 dB: ~1.169e-4 (uncoded BPSK is 1.909e-4, so coded clearly wins).
%
% 2) Messages / bits needed for 100 errors at 10 dB & cap truncation:
%    - At 10 dB, exact coded BER is ~1.18e-6, requiring ~100 / 1.18e-6 ≈ 8.5e7
%      message bits (~2.1e7 messages) to collect 100 errors.
%    - With maxBits = 3e7 message bits (30 batches of Nb = 1e6 messages =
%      4e6 bits/batch), points 0:1:9 dB all reach >= 100 errors (at 9 dB,
%      BER ≈ 1.46e-5 needs ~6.8e6 bits), while 10 dB hits the 3e7-bit cap
%      (~35 errors) and is flagged/truncated from the main curve.
%
% 3) Exact crossover and horizontal coding gain at BER = 1e-5 (via fzero):
%    - Crossover against uncoded BPSK: Eb/N0 = 5.85 dB (BER = 2.78e-3).
%    - At BER = 1e-5: uncoded BPSK requires ~9.59 dB while Hamming(7,4)
%      requires ~9.17 dB, giving a horizontal coding gain of ~0.42 dB
%      (printed to full precision below via fzero).
% =========================================================================

% -------------------------------------------------------------------------
% Step 0: Noiseless Gate Check
% -------------------------------------------------------------------------
M0 = randi([0 1], 10000, 4);
C0 = hamming74_encode(M0);
tx0 = bpsk_mapper(reshape(C0.', 1, []), 4/7);
rxBits0 = bpsk_demapper(tx0);
M_hat0 = hamming74_decode(reshape(rxBits0, 7, []).');
assert(isequal(M_hat0, M0), 'Noiseless Hamming(7,4) gate check failed!');
fprintf('Noiseless Hamming(7,4) gate check: 0 errors across 40,000 bits (OK)\n\n');

% -------------------------------------------------------------------------
% Compute Exact Crossover & Coding Gain at BER = 1e-5 via fzero
% -------------------------------------------------------------------------
cross_dB = fzero(@(s) hamming_ber_theory(s, 7, 4) - q_func(sqrt(2 * 10^(s/10))), 5.85);
cross_ber = q_func(sqrt(2 * 10^(cross_dB / 10)));

snr_unc_1e5 = fzero(@(s) q_func(sqrt(2 * 10^(s/10))) - 1e-5, 9.6);
snr_cod_1e5 = fzero(@(s) hamming_ber_theory(s, 7, 4) - 1e-5, 9.0);
gain_1e5_dB = snr_unc_1e5 - snr_cod_1e5;

fprintf('Exact Theory Milestones:\n');
fprintf('  Crossover Eb/N0      = %.2f dB (BER = %.4e)\n', cross_dB, cross_ber);
fprintf('  Uncoded @ BER = 1e-5 = %.2f dB | Coded @ BER = 1e-5 = %.2f dB | Gain = %.2f dB\n\n', ...
        snr_unc_1e5, snr_cod_1e5, gain_1e5_dB);

% -------------------------------------------------------------------------
% Step 1 & 4: Monte Carlo BER Sweep over AWGN (0:1:10 dB)
% -------------------------------------------------------------------------
EbInfo = 1;
Ebc = (4 / 7) * EbInfo;
Nb_msgs = 1e6;               % 1e6 messages = 4e6 message bits per batch
bitsPerBatch = 4 * Nb_msgs;
maxBits = 3e7;

snrVec = 0:1:10;
numPts = length(snrVec);

[ber_exact_th, ber_approx_th, ~] = hamming_ber_theory(snrVec, 7, 4);
g_vec = 10.^(snrVec / 10);
ber_unc_th = q_func(sqrt(2 * g_vec));

ber_sim = nan(1, numPts);
ber_cap = nan(1, numPts);
cap_errs = zeros(1, numPts);

fprintf('Eb/N0 |  nErrTot  |  nMsgBits  |   Sim BER    | Exact Theory | Uncoded BPSK | Status\n');
fprintf('-----------------------------------------------------------------------------------------\n');

for idx = 1:numPts
    EbNo_dB = snrVec(idx);
    
    nErrTot = 0;
    nBitsTot = 0;
    
    while nErrTot < 100 && nBitsTot < maxBits
        M_tx = randi([0 1], Nb_msgs, 4);
        C_tx = hamming74_encode(M_tx);
        
        % Row-major flatten -> BPSK map with Ebc -> AWGN with EbInfo
        tx = bpsk_mapper(reshape(C_tx.', 1, []), Ebc);
        rx = add_awgn(tx, EbInfo, EbNo_dB);
        
        % Hard demap -> unflatten to (N x 7) -> syndrome decode
        rxCodedBits = bpsk_demapper(rx);
        R_rx = reshape(rxCodedBits, 7, []).';
        M_rx = hamming74_decode(R_rx);
        
        nErrTot = nErrTot + sum(M_tx(:) ~= M_rx(:));
        nBitsTot = nBitsTot + bitsPerBatch;
    end
    
    if nErrTot >= 100
        ber_sim(idx) = nErrTot / nBitsTot;
        statusStr = 'OK (>=100 errs)';
    else
        ber_cap(idx) = nErrTot / nBitsTot;
        cap_errs(idx) = nErrTot;
        statusStr = sprintf('CAP REACHED (%d errs)', nErrTot);
    end
    
    dispBer = max(ber_sim(idx), ber_cap(idx), 'omitnan');
    fprintf(' %4.1f | %9d | %10d |  %.4e  |  %.4e  |  %.4e  | %s\n', ...
            EbNo_dB, nErrTot, nBitsTot, dispBer, ber_exact_th(idx), ber_unc_th(idx), statusStr);
end
fprintf('\n');

% -------------------------------------------------------------------------
% Step 3: Light-Theme Plot (Sim Markers, Exact Theory, Uncoded Dashed, 9p^2)
% -------------------------------------------------------------------------
snrFine = 0:0.1:10;
[th_ex_fine, th_ap_fine, ~] = hamming_ber_theory(snrFine, 7, 4);
th_unc_fine = q_func(sqrt(2 * 10.^(snrFine / 10)));

colors = lines(2);
fig = figure(1);
theme(fig, 'light');

semilogy(snrVec, ber_sim, 'o', 'Color', colors(1, :), 'MarkerFaceColor', colors(1, :), ...
         'LineWidth', 1.5, 'MarkerSize', 6);
hold on;
semilogy(snrFine, th_ex_fine, '-', 'Color', colors(1, :), 'LineWidth', 1.6);
semilogy(snrFine, th_unc_fine, 'k--', 'LineWidth', 1.5);
semilogy(snrFine, th_ap_fine, ':', 'Color', colors(2, :), 'LineWidth', 1.4);

% Plot any cap-truncated point as a hollow marker
capIdx = find(~isnan(ber_cap));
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
title('Systematic Hamming(7,4) Hard-Decision BPSK over AWGN');
legend('Hamming(7,4) Sim (>=100 errs)', 'Hamming(7,4) Exact Theory', ...
       'Uncoded BPSK Theory', 'High-SNR Approx (9p^2)', ...
       'Hamming(7,4) Cap (<100 errs)', 'Location', 'southwest');

toc