clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
rng(1);
tic

% =========================================================================
% Quick Sanity Checks on repelem & Implicit Expansion:
%   1) repelem([1 2 3], 1, 2) -> [1 1 2 2 3 3] (block 1's samples come first,
%      matching column-major reshape(rx, N+L, [])).
%   2) Implicit expansion A ./ r with (2 x 3) A and (1 x 3) r divides each
%      column j of A by r(j).
% =========================================================================
assert(isequal(repelem([1 2 3], 1, 2), [1 1 2 2 3 3]), 'repelem order check failed!');
A_demo = [10 20 30; 40 50 60];
r_demo = [2 5 10];
assert(isequal(A_demo ./ r_demo, [5 4 3; 20 10 6]), 'Implicit expansion check failed!');

% =========================================================================
% Predictions Before Running (N = 256, L = 16, M = 2000 blocks/batch,
% maxBits = 3e7, stopping rule: nBlkErrTot >= 100 || nBitsTot >= maxBits):
%
% 1) Whether OFDM BER equals Part 2 single-carrier BER at the same Eb/N0:
%    Yes — identical across all SNRs for both BPSK and 16-QAM. By linearity of
%    expectation, the ensemble BER averaged over blocks depends only on the
%    marginal distribution of |h|^2 on each bit (which is exponential with unit
%    mean, identical to Part 2), while the unitary FFT keeps per-subcarrier
%    AWGN variance equal to N0.
%
% 2) At 24 dB (gamma = 10^2.4 ≈ 251.2), fraction of BPSK blocks with >= 1 error
%    and typical errors per faded block:
%    - A block of N = 256 BPSK bits experiences >= 1 error whenever |h|^2 * gamma
%      drops below ~2–3 (threshold x_th ≈ 2.5 / 251.2 ≈ 0.01), giving a block
%      error rate BLER ≈ P(|h|^2 < 0.01) ≈ 0.01 (about 1% of blocks, vs.
%      BER / N ≈ 1e-3 / 256 ≈ 3.9e-6 if errors were independent!).
%    - Given |h|^2 < 0.01, the average conditional BER across [0, 0.01] is ~0.10,
%      so a faded block fails on ~0.10 * 256 ≈ 25 bits on average (up to ~128 bits
%      in very deep fades).
%
% 3) Number of OFDM blocks BPSK needs at 24 dB to see 100 blocks in error:
%    With BLER ≈ 0.01 (~1%), reaching 100 block errors takes ~100 / 0.01 ≈ 10,000
%    OFDM blocks (5 batches = 2.56e6 bits), well inside the 3e7-bit cap
%    (117,187 BPSK blocks).
%
% 4) Which 16-QAM points (0:2:20 dB) are reliable under the 3e7-bit cap
%    (max 29,296 blocks of 1024 bits):
%    - For 16-QAM, a block of 1024 bits suffers >= 1 error when 0.4 * |h|^2 * gamma
%      drops below ~5 (x_th ≈ 12.5 / gamma). Even at 20 dB (gamma = 100),
%      BLER ≈ 1 - exp(-0.125) ≈ 0.118 (~12%), so 100 block errors require only
%      ~850 blocks (1 batch!). Thus ALL 16-QAM points from 0 to 20 dB easily
%      reach >= 100 block errors in 1 batch and carry NO "few fades" warning.
% =========================================================================

N = 256;
L = 16;
M = 2000;
Eb = 1;
maxBits = 3e7;

% -------------------------------------------------------------------------
% Step 0: Noiseless Verification with Random Flat Rayleigh Gains
% -------------------------------------------------------------------------
for sc = {'bpsk', 'qam16'}
    scheme = sc{1};
    k_b = bits_per_symbol(scheme);
    bits0 = randi([0 1], 1, N * k_b * 100);
    X0 = reshape(map_bits(bits0, scheme, Eb), N, 100);
    tx0 = ofdm_tx(bits0, scheme, Eb, N, L);
    [rx0, H0] = ofdm_flat_channel(tx0, N, L);
    [rxBits0, Z0] = ofdm_rx_eq(rx0, H0, scheme, Eb, N, L);
    [e0, ~] = count_errors(bits0, rxBits0);
    fprintf('Noiseless Flat-Rayleigh Check (%-5s): nErr = %d | max(|Z - X|) = %.4e\n', ...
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

results = cell(size(sweeps, 1), 1);

for s = 1:size(sweeps, 1)
    scheme = sweeps{s, 1};
    snrVec = sweeps{s, 2};
    numPts = length(snrVec);
    
    k_bits = bits_per_symbol(scheme);
    bitsPerBlock = N * k_bits;
    Nb = bitsPerBlock * M;   % Bits per batch of M = 2000 OFDM blocks
    
    ber_sim    = zeros(1, numPts);
    bler_sim   = zeros(1, numPts);
    ber_theory = zeros(1, numPts);
    
    fprintf('=== %s (bits/block = %d, batch = %d blocks = %d bits) ===\n', ...
            upper(scheme), bitsPerBlock, M, Nb);
    fprintf('Eb/N0 |  nErrTot  | nBlkErr |  nBlocks  |   Sim BER   |  Theory BER |   Sim BLER  | BER/N_blk | Status\n');
    fprintf('-----------------------------------------------------------------------------------------------------------\n');
    
    for idx = 1:numPts
        EbNo_dB = snrVec(idx);
        g = 10^(EbNo_dB / 10);
        
        nErrTot    = 0;
        nBlkErrTot = 0;
        nBitsTot   = 0;
        nBlksTot   = 0;
        
        while nBlkErrTot < 100 && nBitsTot < maxBits
            bits = randi([0 1], 1, Nb);
            tx = ofdm_tx(bits, scheme, Eb, N, L);
            [rx_faded, Hmat] = ofdm_flat_channel(tx, N, L);
            rx = add_awgn(rx_faded, Eb, EbNo_dB);
            [rxBits, ~] = ofdm_rx_eq(rx, Hmat, scheme, Eb, N, L);
            
            errMask = (bits ~= rxBits);
            blkErrMask = any(reshape(errMask, bitsPerBlock, M), 1);
            
            nErrTot    = nErrTot + sum(errMask);
            nBlkErrTot = nBlkErrTot + sum(blkErrMask);
            nBitsTot   = nBitsTot + Nb;
            nBlksTot   = nBlksTot + M;
        end
        
        ber_sim(idx)  = nErrTot / nBitsTot;
        bler_sim(idx) = nBlkErrTot / nBlksTot;
        
        if strcmp(scheme, 'bpsk')
            ber_theory(idx) = 0.5 * (1 - sqrt(g / (1 + g)));
        else
            ber_theory(idx) = (3/8) * (1 - sqrt((0.4 * g) / (1 + 0.4 * g)));
        end
        
        if nBlkErrTot >= 100
            statusStr = 'OK (>=100 fades)';
        else
            statusStr = 'FEW INDEP FADES (<100)';
        end
        
        fprintf(' %4.1f | %9d | %7d | %9d | %.4e  | %.4e  | %.4e  | %.4e | %s\n', ...
                EbNo_dB, nErrTot, nBlkErrTot, nBlksTot, ber_sim(idx), ber_theory(idx), ...
                bler_sim(idx), ber_sim(idx) / bitsPerBlock, statusStr);
    end
    fprintf('\n');
    
    results{s} = struct('scheme', scheme, 'snrVec', snrVec, ...
                        'ber_sim', ber_sim, 'bler_sim', bler_sim);
end

% -------------------------------------------------------------------------
% Step 4: Plot OFDM Flat-Rayleigh Markers over Part 2 Theory Curves
% -------------------------------------------------------------------------
EbNo_dB_fine = 0:0.2:24;
g_fine = 10.^(EbNo_dB_fine / 10);

th_bpsk_ray  = 0.5 * (1 - sqrt(g_fine ./ (1 + g_fine)));
th_qam16_ray = (3/8) * (1 - sqrt((0.4 * g_fine) ./ (1 + 0.4 * g_fine)));
th_bpsk_awgn = q_func(sqrt(2 * g_fine));

colors = lines(2);
figure(1);
semilogy(results{1}.snrVec, results{1}.ber_sim, 'o', 'Color', colors(1, :), ...
         'LineWidth', 1.5, 'MarkerSize', 7);
hold on;
semilogy(EbNo_dB_fine, th_bpsk_ray, '-', 'Color', colors(1, :), 'LineWidth', 1.5);

semilogy(results{2}.snrVec, results{2}.ber_sim, 'd', 'Color', colors(2, :), ...
         'LineWidth', 1.5, 'MarkerSize', 7);
semilogy(EbNo_dB_fine, th_qam16_ray, '-', 'Color', colors(2, :), 'LineWidth', 1.5);

semilogy(EbNo_dB_fine, th_bpsk_awgn, 'k--', 'LineWidth', 1.5);

grid on;
ylim([1e-4 1]);
xlim([0 24]);
xlabel('E_b/N_0 (dB)');
ylabel('Bit Error Rate (BER)');
title('OFDM (N = 256, L = 16) over Flat Rayleigh Fading vs. Part 2 Theory');
legend('OFDM BPSK Flat-Rayleigh (Sim)', 'Part 2 BPSK Rayleigh Theory', ...
       'OFDM 16-QAM Flat-Rayleigh (Sim)', 'Part 2 16-QAM Rayleigh Approx', ...
       'BPSK AWGN Theory (Ref)', 'Location', 'southwest');

toc

% =========================================================================
% Report Sentence:
%   Averaged across many OFDM blocks, uncoded OFDM over frequency-flat
%   Rayleigh fading achieves the exact same average BER as single-carrier
%   transmission, but because all subcarriers in a symbol share a single fading
%   coefficient, bit errors arrive in concentrated bursts during deep block
%   fades—motivating frequency/time interleaving and forward error correction
%   in T3.7-T3.8.
% =========================================================================