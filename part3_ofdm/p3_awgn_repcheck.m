clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
rng(1);

% =========================================================================
% Step 0 Sanity Gate Predictions (AWGN Only, Rate-1/5 Repetition, Soft MRC):
%   - Because EbInfo = 1 is passed to add_awgn while Ebc = EbInfo / 5 = 0.2
%     is passed to map_bits, each of the 5 BPSK copies has SNR Ebc/N0 = gamma/5.
%     Summing the 5 real(Y) copies restores total SNR = 5 * (gamma/5) = gamma,
%     so the coded AWGN BER must land IDENTICALLY on Q(sqrt(2*gamma)):
%       * At Eb/N0 = 4 dB: BER ≈ 1.250e-2 (T1.4 value)
%       * At Eb/N0 = 6 dB: BER ≈ 2.388e-3 (T1.4 value)
% =========================================================================

N = 256;
EbInfo = 1;
Ebc = EbInfo / 5;
nDataPerBlk = 51;
R = 16; C = 16;
M = 10000;   % 510,000 data bits per point

snrCheck = [4, 6];
fprintf('=== Step 0: AWGN Rate-1/5 Soft-Combined Sanity Gate (BPSK) ===\n');
for idx = 1:length(snrCheck)
    EbNo_dB = snrCheck(idx);
    g = 10^(EbNo_dB / 10);
    
    dataBits = randi([0 1], 1, nDataPerBlk * M);
    codedBits = rep_encode(dataBits, 'blockwise', 'bpsk');
    interlBits = interleave(codedBits, R, C);
    
    X = reshape(map_bits(interlBits, 'bpsk', Ebc), N, M);
    Y = add_awgn(X, EbInfo, EbNo_dB);   % H = 1 (AWGN only)
    
    softMetric = real(Y(:)).';
    deinterlMetric = deinterleave(softMetric, R, C);
    decBits = rep_decode(deinterlMetric, 'soft', 'blockwise', 'bpsk');
    
    [nErr, ber_sim] = count_errors(dataBits, decBits);
    ber_uncoded = q_func(sqrt(2 * g));
    
    fprintf('  Eb/N0 = %d dB | nErr = %5d / %d | Coded AWGN BER = %.4e | Uncoded Q(sqrt(2g)) = %.4e\n', ...
            EbNo_dB, nErr, length(dataBits), ber_sim, ber_uncoded);
end
fprintf('\n');

% =========================================================================
% Evaluate Step 2 Theory Curves to Verify Exact Predictions Before Sweeping:
% =========================================================================
snrBpsk = 0:2:16;
[th_flat_soft, th_flat_hard, th_fs_hard, th_fs_soft] = p3_theory_coded(snrBpsk, 'bpsk');
g_vec = 10.^(snrBpsk / 10);
th_uncoded = 0.5 * (1 - sqrt(g_vec ./ (1 + g_vec)));

fprintf('=== BPSK Numerical Theory Values (0:2:16 dB) ===\n');
fprintf('Eb/N0 | Uncoded Ray | Flat Soft   | Flat Hard   | FS Hard     | FS Soft MRC\n');
fprintf('-----------------------------------------------------------------------------\n');
for k = 1:length(snrBpsk)
    fprintf(' %4.1f | %.4e  | %.4e  | %.4e  | %.4e  | %.4e\n', ...
            snrBpsk(k), th_uncoded(k), th_flat_soft(k), th_flat_hard(k), th_fs_hard(k), th_fs_soft(k));
end
fprintf('\n');

% High-SNR 14 dB and 16 dB data-bit requirements for 100 errors in FS Soft MRC:
for snrTest = [14, 16]
    [~, ~, ~, b_fs_s] = p3_theory_coded(snrTest, 'bpsk');
    reqBits = ceil(100 / b_fs_s);
    fprintf('  BPSK FS Soft MRC @ %d dB: Theory BER = %.4e -> ~%d data bits needed for 100 errors (Cap = 3e7)\n', ...
            snrTest, b_fs_s, reqBits);
end

% 16-QAM 20 dB theory check:
[~, th16_flat_hard, th16_fs_hard, ~] = p3_theory_coded(20, 'qam16');
g20 = 10^(20 / 10);
th16_uncoded = (3/8) * (1 - sqrt((0.4 * g20) / (1 + 0.4 * g20)));
fprintf('\n  16-QAM @ 20 dB: Uncoded = %.4e | Flat Hard = %.4e | FS Hard = %.4e\n', ...
        th16_uncoded, th16_flat_hard, th16_fs_hard);