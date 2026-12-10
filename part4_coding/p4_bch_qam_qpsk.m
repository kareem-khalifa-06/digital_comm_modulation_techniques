clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
rng(1);
tic

% =========================================================================
% Bit Grouping Design Decision (255 coded bits per BCH codeword):
%   - Option A (Selected): Concatenate multiples of 4 BCH codewords
%     (4 * 255 = 1,020 coded bits per super-block). Because 1,020 is divisible
%     by both 2 (510 QPSK symbols) and 4 (255 16-QAM symbols), zero padding is
%     required, zero transmit energy is wasted, and Ebc = (131/255)*EbInfo
%     remains exact.
%
% Predictions Before Running (T4.6 QPSK + BCH vs. 16-QAM + BCH vs. Uncoded QPSK):
%
% 1) QPSK + BCH(255,131):
%    - Gray-coded QPSK has the exact same per-bit error probability
%      p = Q(sqrt(2 * gamma_c)) as BPSK at the same Ebc/N0, so QPSK + BCH
%      overlays the BPSK + BCH curve identically (reaching BER = 1e-5 at
%      ~4.84 dB, a ~4.75 dB coding gain over uncoded QPSK's 9.59 dB).
%
% 2) 16-QAM + BCH(255,131):
%    - 16-QAM requires ~3.73-3.98 dB higher Eb/N0 than QPSK for the same
%      raw coded-bit BER p, shifting its BCH waterfall curve ~3.8 dB to the
%      right (reaching BER = 1e-5 at ~8.60 dB vs. uncoded 16-QAM's 13.43 dB ->
%      ~4.83 dB coding gain over uncoded 16-QAM).
%    - Because each 16-QAM symbol mixes 2 sign bits (lower error rate) and 2
%      magnitude bits (higher error rate), simulated 16-QAM + BCH BER may
%      exhibit a slight deviation from homogeneous bch_ber_theory(p_avg).
%
% 3) Fairest Spectral-Efficiency Comparison at BER = 1e-5:
%    - 16-QAM + BCH(255,131) delivers 4 * (131/255) = 2.055 information
%      bits/symbol, virtually matching uncoded QPSK's 2.000 bits/symbol!
%    - At BER = 1e-5, 16-QAM + BCH requires ~8.60 dB whereas uncoded QPSK
%      requires 9.59 dB — so 16-QAM + BCH WINS by ~0.99 dB (~1.0 dB) at
%      slightly higher spectral efficiency (2.055 vs. 2.000 bits/symbol)!
% =========================================================================

EbInfo = 1;
Ebc = (131 / 255) * EbInfo;

% -------------------------------------------------------------------------
% Step 0: Raw Coded-Bit BER Gate at Eb/N0 = 6 dB for Both QPSK & 16-QAM
% -------------------------------------------------------------------------
M_gate = randi([0 1], 2000, 131);   % 2000 is divisible by 4 (510,000 coded bits)
C_gate = bch255131_codec('encode', M_gate);
bits_gate = reshape(C_gate.', 1, []);

gc_6dB = (131 / 255) * 10^(6 / 10);

% QPSK Gate
rx_qpsk_g = add_awgn(map_bits(bits_gate, 'qpsk', Ebc), EbInfo, 6);
raw_qpsk_sim = mean(bits_gate ~= demap_symbols(rx_qpsk_g, 'qpsk', Ebc));
raw_qpsk_th  = q_func(sqrt(2 * gc_6dB));

% 16-QAM Gate (3-term exact Gray formula)
rx_qam_g = add_awgn(map_bits(bits_gate, 'qam16', Ebc), EbInfo, 6);
raw_qam_sim = mean(bits_gate ~= demap_symbols(rx_qam_g, 'qam16', Ebc));
u_6 = sqrt(0.8 * gc_6dB);
raw_qam_th  = 0.75 * q_func(u_6) + 0.50 * q_func(3 * u_6) - 0.25 * q_func(5 * u_6);

fprintf('=== Step 0: Raw Coded-Bit BER Gate at Eb/N0 = 6 dB ===\n');
fprintf('  QPSK   raw BER: Sim = %.4e | Theory = %.4e (Ratio = %.4f)\n', ...
        raw_qpsk_sim, raw_qpsk_th, raw_qpsk_sim / raw_qpsk_th);
fprintf('  16-QAM raw BER: Sim = %.4e | Theory = %.4e (Ratio = %.4f)\n\n', ...
        raw_qam_sim, raw_qam_th, raw_qam_sim / raw_qam_th);

% -------------------------------------------------------------------------
% Step 1: Sweeps for QPSK + BCH (2.0:0.5:5.0 dB) & 16-QAM + BCH (5.5:0.5:8.5 dB)
% -------------------------------------------------------------------------
schemes = {
    'qpsk',  2.0:0.5:5.0;
    'qam16', 5.5:0.5:8.5
};

wordsPerBatch = 2000;   % Multiple of 4 (2000 * 255 = 510,000 coded bits)
maxWords = 2e5;
simData = cell(2, 1);

for s = 1:2
    scheme = schemes{s, 1};
    snrVec = schemes{s, 2};
    numPts = length(snrVec);
    
    gc_vec = (131 / 255) * 10.^(snrVec / 10);
    if strcmp(scheme, 'qpsk')
        p_vec = q_func(sqrt(2 * gc_vec));
    else
        u_vec = sqrt(0.8 * gc_vec);
        p_vec = 0.75 * q_func(u_vec) + 0.50 * q_func(3 * u_vec) - 0.25 * q_func(5 * u_vec);
    end
    [ber_th, pw_th] = bch_ber_theory(p_vec, 255, 18);
    
    ber_sim = nan(1, numPts);
    ber_cap = nan(1, numPts);
    cap_werrs = zeros(1, numPts);
    
    fprintf('=== %s + BCH(255,131) Sweep ===\n', upper(scheme));
    fprintf('Eb/N0 | nWordErr |  nWords  |   Sim BER    | Theory BER   | Sim / Th | Status\n');
    fprintf('--------------------------------------------------------------------------------\n');
    
    for idx = 1:numPts
        EbNo_dB = snrVec(idx);
        nWordErr = 0; nBitErr = 0; nWordsTot = 0;
        
        while nWordErr < 100 && nWordsTot < maxWords
            M_tx = randi([0 1], wordsPerBatch, 131);
            C_tx = bch255131_codec('encode', M_tx);
            
            tx = map_bits(reshape(C_tx.', 1, []), scheme, Ebc);
            rx = add_awgn(tx, EbInfo, EbNo_dB);
            R_rx = reshape(demap_symbols(rx, scheme, Ebc), 255, []).';
            
            [M_rx, ~] = bch255131_codec('decode', R_rx);
            errMat = (M_tx ~= M_rx);
            nWordErr  = nWordErr + sum(any(errMat, 2));
            nBitErr   = nBitErr + sum(errMat(:));
            nWordsTot = nWordsTot + wordsPerBatch;
        end
        
        if nWordErr >= 100
            ber_sim(idx) = nBitErr / (nWordsTot * 131);
            statusStr = 'OK (>=100 word errs)';
        else
            ber_cap(idx) = nBitErr / (nWordsTot * 131);
            cap_werrs(idx) = nWordErr;
            statusStr = sprintf('CAP (%d word errs)', nWordErr);
        end
        
        dispBer = max(ber_sim(idx), ber_cap(idx), 'omitnan');
        fprintf(' %4.1f | %8d | %8d |  %.4e  |  %.4e  |  %.4f  | %s\n', ...
                EbNo_dB, nWordErr, nWordsTot, dispBer, ber_th(idx), dispBer / ber_th(idx), statusStr);
    end
    fprintf('\n');
    
    simData{s} = struct('scheme', scheme, 'snr', snrVec, 'ber_sim', ber_sim, ...
                        'ber_cap', ber_cap, 'cap_werrs', cap_werrs, 'ber_th', ber_th);
end

% -------------------------------------------------------------------------
% Step 2: Compute Exact BER = 1e-5 Milestones & Print Summary Table
% -------------------------------------------------------------------------
qpsk_unc_fn  = @(s) q_func(sqrt(2 * 10^(s / 10)));
qam16_unc_fn = @(s) 0.75*q_func(sqrt(0.8*10^(s/10))) + 0.50*q_func(3*sqrt(0.8*10^(s/10))) - 0.25*q_func(5*sqrt(0.8*10^(s/10)));
qpsk_bch_fn  = @(s) bch_ber_theory(qpsk_unc_fn(s + 10*log10(131/255)), 255, 18);
qam16_bch_fn = @(s) bch_ber_theory(qam16_unc_fn(s + 10*log10(131/255)), 255, 18);

snr_qpsk_unc  = fzero(@(s) qpsk_unc_fn(s)  - 1e-5, 9.6);
snr_qpsk_bch  = fzero(@(s) qpsk_bch_fn(s)  - 1e-5, 4.8);
snr_qam16_unc = fzero(@(s) qam16_unc_fn(s) - 1e-5, 13.4);
snr_qam16_bch = fzero(@(s) qam16_bch_fn(s) - 1e-5, 8.6);

fprintf('=== Summary Comparison Table at BER = 1e-5 ===\n');
fprintf('System         | Eb/N0 @ 1e-5 | Coding Gain | Info Bits / Symbol\n');
fprintf('----------------------------------------------------------------\n');
fprintf('Uncoded QPSK   |   %6.2f dB  |     ---     |       2.000\n', snr_qpsk_unc);
fprintf('QPSK + BCH     |   %6.2f dB  |   %5.2f dB  |       %.3f\n', snr_qpsk_bch, snr_qpsk_unc - snr_qpsk_bch, 2 * 131 / 255);
fprintf('Uncoded 16-QAM |   %6.2f dB  |     ---     |       4.000\n', snr_qam16_unc);
fprintf('16-QAM + BCH   |   %6.2f dB  |   %5.2f dB  |       %.3f\n\n', snr_qam16_bch, snr_qam16_unc - snr_qam16_bch, 4 * 131 / 255);

% -------------------------------------------------------------------------
% Step 3: Light-Theme Comparison Figure (Uncoded vs. BCH for QPSK & 16-QAM)
% -------------------------------------------------------------------------
snrFine = 0:0.1:14;
th_qpsk_unc  = arrayfun(qpsk_unc_fn, snrFine);
th_qpsk_bch  = arrayfun(qpsk_bch_fn, snrFine);
th_qam16_unc = arrayfun(qam16_unc_fn, snrFine);
th_qam16_bch = arrayfun(qam16_bch_fn, snrFine);

colors = lines(2);
fig = figure(1);
theme(fig, 'light');

% QPSK curves (blue)
semilogy(simData{1}.snr, simData{1}.ber_sim, 'o', 'Color', colors(1, :), ...
         'MarkerFaceColor', colors(1, :), 'LineWidth', 1.5, 'MarkerSize', 6);
hold on;
semilogy(snrFine, th_qpsk_bch, '-', 'Color', colors(1, :), 'LineWidth', 1.6);
semilogy(snrFine, th_qpsk_unc, '--', 'Color', colors(1, :), 'LineWidth', 1.4);

% 16-QAM curves (red/orange)
semilogy(simData{2}.snr, simData{2}.ber_sim, 's', 'Color', colors(2, :), ...
         'MarkerFaceColor', colors(2, :), 'LineWidth', 1.5, 'MarkerSize', 6);
semilogy(snrFine, th_qam16_bch, '-', 'Color', colors(2, :), 'LineWidth', 1.6);
semilogy(snrFine, th_qam16_unc, '--', 'Color', colors(2, :), 'LineWidth', 1.4);

% Hollow markers for any cap-truncated points
for s = 1:2
    capIdx = find(~isnan(simData{s}.ber_cap) & simData{s}.ber_cap >= 1e-6);
    mk = 'o'; if s == 2, mk = 's'; end
    for ci = capIdx
        semilogy(simData{s}.snr(ci), simData{s}.ber_cap(ci), mk, 'Color', colors(s, :), ...
                 'MarkerFaceColor', 'none', 'LineWidth', 1.5, 'MarkerSize', 7);
    end
end

grid on;
ylim([1e-6 1]);
xlim([0 14]);
xlabel('E_b/N_0 (dB) [Information Bit]');
ylabel('Bit Error Rate (BER)');
title('BCH(255,131, t=18) Hard-Decision QPSK vs. 16-QAM over AWGN');
legend('QPSK + BCH Sim', 'QPSK + BCH Theory', 'Uncoded QPSK Theory', ...
       '16-QAM + BCH Sim', '16-QAM + BCH Theory', 'Uncoded 16-QAM Theory', ...
       'Location', 'southwest');

toc