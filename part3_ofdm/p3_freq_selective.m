clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
rng(1);
tic

% =========================================================================
% Quick 2x3 Matrix Check for add_awgn & ofdm_freq_channel:
%   Verifies that add_awgn(Hmat .* X, Eb, EbN0_dB) accepts a 2-D matrix and
%   returns an output of identical dimensions.
% =========================================================================
X_demo = [1 -1 1; -1 1 -1];
[Y_demo, H_demo] = ofdm_freq_channel(X_demo, 1, 10);
assert(isequal(size(Y_demo), [2, 3]) && isequal(size(H_demo), [2, 3]), ...
       '2x3 matrix dimension check failed!');

% =========================================================================
% Justification for the 100-Bit-Error Stopping Rule:
%   Unlike T3.5 (where all N subcarriers of a block shared one h[m] and one
%   deep fade caused ~15-128 correlated bit errors at once), here each
%   subcarrier draws an independent gain H[k,m]. Across BPSK subcarriers, bit
%   errors are completely independent Bernoulli trials (and within 16-QAM, at
%   most 4 bits share one H[k,m]), so accumulating >= 100 bit errors guarantees
%   ~10% (1/sqrt(100)) binomial precision without needing a block-error rule.
% =========================================================================

% =========================================================================
% Predictions Before Running (N = 256, M = 2000 OFDM symbols/batch,
% maxBits = 3e7, stopping rule: nErrTot >= 100 || nBitsTot >= maxBits):
%
% 1) BER vs. Part 2 curve and vs. T3.5 flat-Rayleigh results:
%    Identical average BER to both Part 2 single-carrier Rayleigh and T3.5
%    block-flat OFDM across all SNRs (falling as 1/(4*gamma) for BPSK and
%    15/(32*gamma) for 16-QAM), because every subcarrier still has the same
%    exponentially distributed marginal channel power |H[k,m]|^2 ~ Exp(1).
%
% 2) Measured BLER at 10 dB and 24 dB for BPSK (N = 256 bits/block), from the
%    independent-error formula BLER_indep = 1 - (1 - BER)^256:
%    - At 10 dB (BER ≈ 2.33e-2): BLER ≈ 1 - (1 - 0.0233)^256 ≈ 0.9976 (99.8%,
%      nearly every block has at least one error, vs. only 34.2% in T3.5!).
%    - At 24 dB (BER ≈ 9.92e-4): BLER ≈ 1 - (1 - 9.92e-4)^256 ≈ 0.224 (22.4%,
%      over 14x higher than T3.5's 1.54%!).
%
% 3) Errors per bad block at 24 dB for BPSK:
%    With N*BER ≈ 256 * 9.92e-4 = 0.254 expected errors per block (Poisson
%    mean lambda = 0.254), conditioning on >= 1 error gives:
%      E[errors | >= 1 error] = lambda / (1 - exp(-lambda))
%                             = 0.254 / (1 - exp(-0.254)) ≈ 1.13 errors/bad block
%    (very close to 1, compared to 15.5 errors/bad block in T3.5!).
%
% 4) Whether any SNR point needs more than one batch (M = 2000 symbols/batch):
%    No — even at the highest SNR tested (24 dB for BPSK, BER ≈ 9.92e-4), one
%    batch of 2000 * 256 = 512,000 bits produces ~508 bit errors (>= 100), and
%    for 16-QAM at 20 dB (BER ≈ 4.6e-3), one batch of 2,048,000 bits produces
%    ~9,400 bit errors. Every single point finishes in 1 batch!
% =========================================================================

% =========================================================================
% Looking Ahead (T3.8 / T3.9 Guess — Rate-1/5 Repetition Code & Interleaver):
%   - Rate-1/5 repetition code will help DRAMATICALLY MORE in T3.6 (independent
%     per-subcarrier fading) than in T3.5 (block-flat fading). In T3.6, the 5
%     copies of a coded bit land on 5 independent subcarriers, achieving full
%     5th-order diversity (BER ~ 1/SNR^5). In T3.5, if all 5 copies sit inside
%     the same flat-faded OFDM block, they all see the exact same deep fade h[m]
%     and fail together (no diversity gain!).
%   - Interleaving: In T3.6, subcarriers are already i.i.d., so interleaving
%     changes nothing. In T3.5, interleaving across subcarriers of a single
%     block still sees the same h[m], so ONLY interleaving across MULTIPLE OFDM
%     blocks (time interleaving across independent coherence blocks) breaks up
%     the burst fades and restores diversity!
% =========================================================================

N = 256;
M = 2000;
Eb = 1;
maxBits = 3e7;

% -------------------------------------------------------------------------
% Step 0: Noiseless Verification with Random Independent Per-Subcarrier Hmat
% -------------------------------------------------------------------------
for sc = {'bpsk', 'qam16'}
    scheme = sc{1};
    k_b = bits_per_symbol(scheme);
    bits0 = randi([0 1], 1, N * k_b * 100);
    X0 = reshape(map_bits(bits0, scheme, Eb), N, 100);
    H0 = rayleigh_channel(size(X0));
    Y0 = H0 .* X0;
    Z0 = Y0 ./ H0;
    rxBits0 = demap_symbols(Z0(:).', scheme, Eb);
    [e0, ~] = count_errors(bits0, rxBits0);
    fprintf('Noiseless Freq-Selective Check (%-5s): nErr = %d | max(|Z - X|) = %.4e\n', ...
            upper(scheme), e0, max(abs(Z0(:) - X0(:))));
end
fprintf('\n');

% -------------------------------------------------------------------------
% Step 2 & 3: BER & BLER Sweeps (BPSK: 0:2:24 dB, 16-QAM: 0:2:20 dB)
% -------------------------------------------------------------------------
sweeps = {
    'bpsk',  0:2:24;
    'qam16', 0:2:20
};

results_fs = cell(size(sweeps, 1), 1);

for s = 1:size(sweeps, 1)
    scheme = sweeps{s, 1};
    snrVec = sweeps{s, 2};
    numPts = length(snrVec);
    
    k_bits = bits_per_symbol(scheme);
    bitsPerBlock = N * k_bits;
    Nb = bitsPerBlock * M;
    
    ber_sim    = zeros(1, numPts);
    bler_sim   = zeros(1, numPts);
    ber_theory = zeros(1, numPts);
    
    fprintf('=== %s Freq-Selective (bits/block = %d, batch = %d blocks = %d bits) ===\n', ...
            upper(scheme), bitsPerBlock, M, Nb);
    fprintf('Eb/N0 |  nErrTot  |  nBitsTot  |   Sim BER   |  Part2 Theory |  Meas BLER  |  Indep BLER | Err/BadBlk\n');
    fprintf('--------------------------------------------------------------------------------------------------------\n');
    
    for idx = 1:numPts
        EbNo_dB = snrVec(idx);
        g = 10^(EbNo_dB / 10);
        
        nErrTot    = 0;
        nBlkErrTot = 0;
        nBitsTot   = 0;
        nBlksTot   = 0;
        
        while nErrTot < 100 && nBitsTot < maxBits
            bits = randi([0 1], 1, Nb);
            X = reshape(map_bits(bits, scheme, Eb), N, M);
            
            [Y, Hmat] = ofdm_freq_channel(X, Eb, EbNo_dB);
            Z = Y ./ Hmat;
            rxBits = demap_symbols(Z(:).', scheme, Eb);
            
            errMask = (bits ~= rxBits);
            blkErrMask = any(reshape(errMask, bitsPerBlock, M), 1);
            
            nErrTot    = nErrTot + sum(errMask);
            nBlkErrTot = nBlkErrTot + sum(blkErrMask);
            nBitsTot   = nBitsTot + Nb;
            nBlksTot   = nBlksTot + M;
        end
        
        ber_sim(idx)  = nErrTot / nBitsTot;
        bler_sim(idx) = nBlkErrTot / nBlksTot;
        indep_bler    = 1 - (1 - ber_sim(idx))^bitsPerBlock;
        err_per_bad   = nErrTot / max(nBlkErrTot, 1);
        
        if strcmp(scheme, 'bpsk')
            ber_theory(idx) = 0.5 * (1 - sqrt(g / (1 + g)));
        else
            ber_theory(idx) = (3/8) * (1 - sqrt((0.4 * g) / (1 + 0.4 * g)));
        end
        
        fprintf(' %4.1f | %9d | %10d | %.4e  |  %.4e   | %.4e  | %.4e  |   %6.2f\n', ...
                EbNo_dB, nErrTot, nBitsTot, ber_sim(idx), ber_theory(idx), ...
                bler_sim(idx), indep_bler, err_per_bad);
    end
    fprintf('\n');
    
    results_fs{s} = struct('scheme', scheme, 'snrVec', snrVec, ...
                           'ber_sim', ber_sim, 'bler_sim', bler_sim);
end

% -------------------------------------------------------------------------
% Reference T3.5 Flat-Fading Curves (Computed with Same Seed/Chain for Hollow Markers)
% -------------------------------------------------------------------------
rng(1);
results_flat = cell(size(sweeps, 1), 1);
for s = 1:size(sweeps, 1)
    scheme = sweeps{s, 1};
    snrVec = sweeps{s, 2};
    k_bits = bits_per_symbol(scheme);
    bitsPerBlock = N * k_bits;
    Nb = bitsPerBlock * M;
    ber_flat = zeros(1, length(snrVec));
    for idx = 1:length(snrVec)
        EbNo_dB = snrVec(idx);
        nErrTot = 0; nBlkErrTot = 0; nBitsTot = 0;
        while nBlkErrTot < 100 && nBitsTot < maxBits
            bits = randi([0 1], 1, Nb);
            tx = ofdm_tx(bits, scheme, Eb, N, 16);
            [rx_faded, Hmat] = ofdm_flat_channel(tx, N, 16);
            rx = add_awgn(rx_faded, Eb, EbNo_dB);
            [rxBits, ~] = ofdm_rx_eq(rx, Hmat, scheme, Eb, N, 16);
            errMask = (bits ~= rxBits);
            nErrTot = nErrTot + sum(errMask);
            nBlkErrTot = nBlkErrTot + sum(any(reshape(errMask, bitsPerBlock, M), 1));
            nBitsTot = nBitsTot + Nb;
        end
        ber_flat(idx) = nErrTot / nBitsTot;
    end
    results_flat{s} = ber_flat;
end

% -------------------------------------------------------------------------
% Step 4: Plot T3.6 Filled Markers + T3.5 Hollow Markers + Part 2 Theory
% -------------------------------------------------------------------------
EbNo_dB_fine = 0:0.2:24;
g_fine = 10.^(EbNo_dB_fine / 10);

th_bpsk_ray  = 0.5 * (1 - sqrt(g_fine ./ (1 + g_fine)));
th_qam16_ray = (3/8) * (1 - sqrt((0.4 * g_fine) ./ (1 + 0.4 * g_fine)));
th_bpsk_awgn = q_func(sqrt(2 * g_fine));

colors = lines(2);
figure(1);
% BPSK: filled circles (T3.6), hollow circles (T3.5), solid line (Part 2 theory)
semilogy(results_fs{1}.snrVec, results_fs{1}.ber_sim, 'o', ...
         'Color', colors(1, :), 'MarkerFaceColor', colors(1, :), ...
         'LineWidth', 1.5, 'MarkerSize', 6);
hold on;
semilogy(results_fs{1}.snrVec, results_flat{1}, 'o', ...
         'Color', colors(1, :), 'MarkerFaceColor', 'none', ...
         'LineWidth', 1.2, 'MarkerSize', 8);
semilogy(EbNo_dB_fine, th_bpsk_ray, '-', 'Color', colors(1, :), 'LineWidth', 1.5);

% 16-QAM: filled diamonds (T3.6), hollow diamonds (T3.5), solid line (Part 2 approx)
semilogy(results_fs{2}.snrVec, results_fs{2}.ber_sim, 'd', ...
         'Color', colors(2, :), 'MarkerFaceColor', colors(2, :), ...
         'LineWidth', 1.5, 'MarkerSize', 6);
semilogy(results_fs{2}.snrVec, results_flat{2}, 'd', ...
         'Color', colors(2, :), 'MarkerFaceColor', 'none', ...
         'LineWidth', 1.2, 'MarkerSize', 8);
semilogy(EbNo_dB_fine, th_qam16_ray, '-', 'Color', colors(2, :), 'LineWidth', 1.5);

% AWGN BPSK reference
semilogy(EbNo_dB_fine, th_bpsk_awgn, 'k--', 'LineWidth', 1.5);

grid on;
ylim([1e-4 1]);
xlim([0 24]);
xlabel('E_b/N_0 (dB)');
ylabel('Bit Error Rate (BER)');
title('OFDM Freq-Selective (T3.6) vs. Block-Flat (T3.5) Rayleigh Fading');
legend('BPSK Freq-Selective (T3.6)', 'BPSK Block-Flat (T3.5)', 'Part 2 BPSK Theory', ...
       '16-QAM Freq-Selective (T3.6)', '16-QAM Block-Flat (T3.5)', 'Part 2 16-QAM Approx', ...
       'BPSK AWGN Theory (Ref)', 'Location', 'southwest');

toc