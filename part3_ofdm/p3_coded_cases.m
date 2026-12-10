clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
rng(1);
tic

% =========================================================================
% Predictions Before Running (T3.9 Coded vs. Uncoded OFDM Sweeps):
%
% Sweep range & cap justification:
%   - BPSK swept over 0:2:16 dB (cap = 3e7 data bits). At 14 dB, BPSK FS Soft
%     MRC BER ≈ 1.48e-5 (~6.8e6 data bits for 100 errors, well within cap);
%     at 16 dB, BER ≈ 1.63e-6 (~6.1e7 data bits for 100 errors), so 16 dB hits
%     the 3e7 data-bit cap (~49 errors) and is truncated/flagged accordingly.
%   - 16-QAM swept over 0:2:20 dB (cap = 3e7 data bits), where hard-decision
%     FS repetition has diversity order 3 (BER ~ 1/gamma^3) and reaches >= 100
%     errors up through 20 dB (~3.5e-5, needing ~2.9e6 data bits).
%
% 1) Eb/N0 where coded freq-selective soft BPSK crosses uncoded Rayleigh BPSK:
%    - At 0 dB: uncoded ≈ 0.1464, coded FS soft ≈ 0.1726 (coded is worse due to
%      the Eb/5 split and non-coherent combining threshold losses).
%    - At 2 dB: uncoded ≈ 0.1085, coded FS soft ≈ 0.1021 (coded already wins!).
%    - Exact numerical crossover sits at Eb/N0 ≈ 1.65 dB (~1.6–1.7 dB).
%
% 2) Coded flat soft BPSK vs. uncoded flat BPSK, and flat hard majority:
%    - Coded flat soft MRC overlays the uncoded Rayleigh curve EXACTLY across
%      all SNRs (5 copies sharing one h give total SNR 5*(Eb/5)*|h|^2 = Eb*|h|^2).
%    - Flat hard majority sits ~1.5-2.0 dB WORSE (to the right of) uncoded
%      Rayleigh across all SNRs, because all 5 copies share the same deep fade
%      while hard slicing discards soft amplitude information.
%
% 3) Lowest BPSK curve at 14 dB and improvement factor over uncoded:
%    - Frequency-selective soft MRC is lowest by far: BER ≈ 1.48e-5 vs.
%      uncoded Rayleigh BER ≈ 9.67e-3 — an improvement factor of ~650x (~28 dB
%      vertical reduction, or >15 dB horizontal SNR gain at 1e-4!).
%
% 4) 16-QAM hard-decision repetition in freq-selective fading at 20 dB:
%    - At 20 dB (gamma = 100, gamma_c = 20), per-copy 16-QAM BER is
%      p_bar ≈ (3/8)*(1 - sqrt(8 / 9)) ≈ 0.0214 (~2.1e-2).
%    - Majority-of-5 error probability B(p_bar) ≈ 10 * p_bar^3 ≈ 10 * (0.0214)^3
%      ≈ 9.8e-5, which is ~47x BETTER than uncoded 16-QAM at 20 dB (~4.64e-3)!
% =========================================================================

N = 256;
L = 16;
EbInfo = 1;
Ebc = EbInfo / 5;
maxDataBits = 3e7;

% =========================================================================
% PART A: BPSK Sweeps (0:2:16 dB, 51 data bits/block, 16x16 interleaver)
% =========================================================================
snrBpsk = 0:2:16;
nPtsB = length(snrBpsk);
nDataB = 51;
Rb = 16; Cb = 16;

M_flat = 2000;      % 102,000 data bits/batch for flat cases
M_fs   = 10000;     % 510,000 data bits/batch for freq-selective cases

bpsk_flat_soft = nan(1, nPtsB);
bpsk_flat_hard = nan(1, nPtsB);
bpsk_fs_hard   = nan(1, nPtsB);
bpsk_fs_soft   = nan(1, nPtsB);

fprintf('=== BPSK Coded Sweeps (0:2:16 dB, Cap = %.1e data bits) ===\n', maxDataBits);
fprintf('Eb/N0 | Flat Soft   | Flat Hard   | FS Hard     | FS Soft MRC | Notes\n');
fprintf('--------------------------------------------------------------------------------\n');

for k = 1:nPtsB
    EbNo_dB = snrBpsk(k);
    noteStr = '';
    
    % --- Cases 1 & 2: Coded Flat Rayleigh (Soft MRC & Hard Majority) ---
    nErrFS = 0; nErrFH = 0; nBlkErr = 0; nDataTot = 0;
    Nb_flat = nDataB * M_flat;
    while nBlkErr < 100 && nDataTot < maxDataBits
        dataBits = randi([0 1], 1, Nb_flat);
        codedBits = rep_encode(dataBits, 'blockwise', 'bpsk');
        interlBits = interleave(codedBits, Rb, Cb);
        
        tx = ofdm_tx(interlBits, 'bpsk', Ebc, N, L);
        [rx_faded, Hmat] = ofdm_flat_channel(tx, N, L);
        rx = add_awgn(rx_faded, EbInfo, EbNo_dB);
        
        % Equalize & extract soft/hard metrics
        [rxHardInterl, Z] = ofdm_rx_eq(rx, Hmat, 'bpsk', Ebc, N, L);
        
        % Soft MRC metric: abs(Hmat).^2 .* real(Z) == real(conj(Hmat).*Y)
        softInterl = (abs(Hmat(:)).^2 .* real(Z(:))).';
        
        decSoft = rep_decode(deinterleave(softInterl, Rb, Cb), 'soft', 'blockwise', 'bpsk');
        decHard = rep_decode(deinterleave(rxHardInterl, Rb, Cb), 'hard', 'blockwise', 'bpsk');
        
        errS = (dataBits ~= decSoft);
        errH = (dataBits ~= decHard);
        blkErr = any(reshape(errS | errH, nDataB, M_flat), 1);
        
        nErrFS = nErrFS + sum(errS);
        nErrFH = nErrFH + sum(errH);
        nBlkErr = nBlkErr + sum(blkErr);
        nDataTot = nDataTot + Nb_flat;
    end
    bpsk_flat_soft(k) = nErrFS / nDataTot;
    bpsk_flat_hard(k) = nErrFH / nDataTot;
    
    % --- Cases 3 & 4: Coded Freq-Selective Rayleigh (Hard & Soft MRC) ---
    nErrFSH = 0; nErrFSS = 0; nDataTotFS = 0;
    Nb_fs = nDataB * M_fs;
    while nErrFSS < 100 && nDataTotFS < maxDataBits
        dataBits = randi([0 1], 1, Nb_fs);
        X = ofdm_coded_tx_fs(dataBits, 'bpsk', EbInfo, N, Rb, Cb);
        [Y, Hmat] = ofdm_freq_channel(X, EbInfo, EbNo_dB);
        
        Z = Y ./ Hmat;
        hardInterl = demap_symbols(Z(:).', 'bpsk', Ebc);
        softInterl = real(conj(Hmat(:)) .* Y(:)).';   % Exact MRC metric
        
        decFSH = rep_decode(deinterleave(hardInterl, Rb, Cb), 'hard', 'blockwise', 'bpsk');
        decFSS = rep_decode(deinterleave(softInterl, Rb, Cb), 'soft', 'blockwise', 'bpsk');
        
        nErrFSH = nErrFSH + sum(dataBits ~= decFSH);
        nErrFSS = nErrFSS + sum(dataBits ~= decFSS);
        nDataTotFS = nDataTotFS + Nb_fs;
    end
    
    bpsk_fs_hard(k) = nErrFSH / nDataTotFS;
    if nErrFSS >= 100
        bpsk_fs_soft(k) = nErrFSS / nDataTotFS;
    else
        bpsk_fs_soft(k) = NaN;   % Truncate unreliable <100-error point per spec
        noteStr = sprintf('Cap reached for FS Soft (%d errs in %.1e bits)', nErrFSS, nDataTotFS);
    end
    
    fprintf(' %4.1f | %.4e  | %.4e  | %.4e  | %.4e  | %s\n', ...
            EbNo_dB, bpsk_flat_soft(k), bpsk_flat_hard(k), bpsk_fs_hard(k), bpsk_fs_soft(k), noteStr);
end
fprintf('\n');

results.bpsk = struct('snr', snrBpsk, 'flat_soft', bpsk_flat_soft, ...
                      'flat_hard', bpsk_flat_hard, 'fs_hard', bpsk_fs_hard, ...
                      'fs_soft', bpsk_fs_soft);
save('results_p3.mat', 'results');

% =========================================================================
% PART B: 16-QAM Sweeps (0:2:20 dB, 204 data bits/block, 32x32 interleaver)
% =========================================================================
snrQam = 0:2:20;
nPtsQ = length(snrQam);
nDataQ = 204;
Rq = 32; Cq = 32;

qam_flat_hard = nan(1, nPtsQ);
qam_fs_hard   = nan(1, nPtsQ);

fprintf('=== 16-QAM Coded Sweeps (0:2:20 dB, Hard Majority, Cap = %.1e data bits) ===\n', maxDataBits);
fprintf('Eb/N0 | Flat Hard   | FS Hard     | Notes\n');
fprintf('-----------------------------------------------------------------\n');

for k = 1:nPtsQ
    EbNo_dB = snrQam(k);
    noteStr = '';
    
    % --- Flat Rayleigh 16-QAM Hard Majority ---
    nErrFH = 0; nBlkErr = 0; nDataTot = 0;
    Nb_flat = nDataQ * M_flat;
    while nBlkErr < 100 && nDataTot < maxDataBits
        dataBits = randi([0 1], 1, Nb_flat);
        codedBits = rep_encode(dataBits, 'blockwise', 'qam16');
        interlBits = interleave(codedBits, Rq, Cq);
        
        tx = ofdm_tx(interlBits, 'qam16', Ebc, N, L);
        [rx_faded, Hmat] = ofdm_flat_channel(tx, N, L);
        rx = add_awgn(rx_faded, EbInfo, EbNo_dB);
        
        [rxHardInterl, ~] = ofdm_rx_eq(rx, Hmat, 'qam16', Ebc, N, L);
        decHard = rep_decode(deinterleave(rxHardInterl, Rq, Cq), 'hard', 'blockwise', 'qam16');
        
        errH = (dataBits ~= decHard);
        blkErr = any(reshape(errH, nDataQ, M_flat), 1);
        
        nErrFH = nErrFH + sum(errH);
        nBlkErr = nBlkErr + sum(blkErr);
        nDataTot = nDataTot + Nb_flat;
    end
    qam_flat_hard(k) = nErrFH / nDataTot;
    
    % --- Freq-Selective Rayleigh 16-QAM Hard Majority ---
    nErrFSH = 0; nDataTotFS = 0;
    Nb_fs = nDataQ * M_fs;
    while nErrFSH < 100 && nDataTotFS < maxDataBits
        dataBits = randi([0 1], 1, Nb_fs);
        X = ofdm_coded_tx_fs(dataBits, 'qam16', EbInfo, N, Rq, Cq);
        [Y, Hmat] = ofdm_freq_channel(X, EbInfo, EbNo_dB);
        
        Z = Y ./ Hmat;
        hardInterl = demap_symbols(Z(:).', 'qam16', Ebc);
        decFSH = rep_decode(deinterleave(hardInterl, Rq, Cq), 'hard', 'blockwise', 'qam16');
        
        nErrFSH = nErrFSH + sum(dataBits ~= decFSH);
        nDataTotFS = nDataTotFS + Nb_fs;
    end
    
    if nErrFSH >= 100
        qam_fs_hard(k) = nErrFSH / nDataTotFS;
    else
        qam_fs_hard(k) = NaN;
        noteStr = sprintf('Cap reached for 16-QAM FS Hard (%d errs)', nErrFSH);
    end
    
    fprintf(' %4.1f | %.4e  | %.4e  | %s\n', ...
            EbNo_dB, qam_flat_hard(k), qam_fs_hard(k), noteStr);
end
fprintf('\n');

results.qam16 = struct('snr', snrQam, 'flat_hard', qam_flat_hard, 'fs_hard', qam_fs_hard);
save('results_p3.mat', 'results');

% =========================================================================
% Plotting: Figure 1 (BPSK Coded vs. Uncoded) & Figure 2 (16-QAM Coded vs. Uncoded)
% =========================================================================
snrFineB = 0:0.2:16;
gFineB = 10.^(snrFineB / 10);
[thB_flat_soft, thB_flat_hard, thB_fs_hard, thB_fs_soft] = p3_theory_coded(snrFineB, 'bpsk');
thB_awgn = q_func(sqrt(2 * gFineB));

colors = lines(4);
figure(1);
semilogy(snrBpsk, bpsk_flat_soft, 'o', 'Color', colors(1, :), 'LineWidth', 1.5, 'MarkerSize', 7); hold on;
semilogy(snrFineB, thB_flat_soft, '-', 'Color', colors(1, :), 'LineWidth', 1.5);

semilogy(snrBpsk, bpsk_flat_hard, 's', 'Color', colors(2, :), 'LineWidth', 1.5, 'MarkerSize', 7);
semilogy(snrFineB, thB_flat_hard, '-', 'Color', colors(2, :), 'LineWidth', 1.5);

semilogy(snrBpsk, bpsk_fs_hard, '^', 'Color', colors(3, :), 'LineWidth', 1.5, 'MarkerSize', 7);
semilogy(snrFineB, thB_fs_hard, '-', 'Color', colors(3, :), 'LineWidth', 1.5);

semilogy(snrBpsk, bpsk_fs_soft, 'd', 'Color', colors(4, :), 'MarkerFaceColor', colors(4, :), 'LineWidth', 1.5, 'MarkerSize', 7);
semilogy(snrFineB, thB_fs_soft, '-', 'Color', colors(4, :), 'LineWidth', 1.5);

semilogy(snrFineB, thB_awgn, 'k--', 'LineWidth', 1.5);

grid on;
ylim([1e-5 1]);
xlim([0 16]);
xlabel('E_b/N_0 (dB) [Information Bit]');
ylabel('Bit Error Rate (BER)');
title('OFDM BPSK with Rate-1/5 Repetition Coding (T3.9)');
legend('Flat Soft MRC (Sim)', 'Uncoded / Flat Soft Theory', ...
       'Flat Hard Majority (Sim)', 'Flat Hard Theory', ...
       'Freq-Sel Hard Majority (Sim)', 'Freq-Sel Hard Theory', ...
       'Freq-Sel Soft MRC (Sim)', 'Freq-Sel Soft MRC Theory', ...
       'BPSK AWGN Theory (Ref)', 'Location', 'southwest');

snrFineQ = 0:0.2:20;
gFineQ = 10.^(snrFineQ / 10);
[~, thQ_flat_hard, thQ_fs_hard, ~] = p3_theory_coded(snrFineQ, 'qam16');
thQ_uncoded = (3/8) * (1 - sqrt((0.4 * gFineQ) ./ (1 + 0.4 * gFineQ)));

figure(2);
semilogy(snrFineQ, thQ_uncoded, 'k-', 'LineWidth', 1.5); hold on;
semilogy(snrQam, qam_flat_hard, 's', 'Color', colors(2, :), 'LineWidth', 1.5, 'MarkerSize', 7);
semilogy(snrFineQ, thQ_flat_hard, '-', 'Color', colors(2, :), 'LineWidth', 1.5);
semilogy(snrQam, qam_fs_hard, '^', 'Color', colors(3, :), 'LineWidth', 1.5, 'MarkerSize', 7);
semilogy(snrFineQ, thQ_fs_hard, '-', 'Color', colors(3, :), 'LineWidth', 1.5);

grid on;
ylim([1e-5 1]);
xlim([0 20]);
xlabel('E_b/N_0 (dB) [Information Bit]');
ylabel('Bit Error Rate (BER)');
title('OFDM 16-QAM with Rate-1/5 Repetition Coding (Hard Majority, T3.9)');
legend('Uncoded 16-QAM Rayleigh Approx', ...
       'Flat Hard Majority (Sim)', 'Flat Hard Approx', ...
       'Freq-Sel Hard Majority (Sim)', 'Freq-Sel Hard Approx', ...
       'Location', 'southwest');

toc