clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
rng(1);

% =========================================================================
% Predictions Before Running (16-QAM FS Coded Channel at Eb/N0 = 16 dB):
%
% 1) Raw coded-bit BER (mean(hardInterl ~= interlBits)):
%    - At Eb/N0 = 16 dB (gamma_c = 16 - 6.99 = 9.01 dB), exact 3-term Gray
%      16-QAM Rayleigh BER is 5.133e-2 (simulated ~5.12e-2, ratio ~1.00).
%
% 2) Raw BER by bit class (pos_in_sym = mod(pos - 1, 4)):
%    - Classes 0, 2 are sign bits (b0, b2); classes 1, 3 are magnitude bits
%      (b1, b3), with magnitude/sign error ratio ~1.85-1.90.
%
% 3) Copy-class histogram across the 204 data bits (32x32 interleaver, 'blockwise'):
%    - Each 204-bit shift advances 6 rows and 12 columns in the 32x32 matrix;
%      while 12 columns is 0 (mod 4), the 6-row advance shifts the output bit
%      index by +6 == 2 (mod 4), toggling sign (0,2) <-> magnitude (1,3) on
%      alternate copies! Thus 50% of data bits (102/204) get m = 2 magnitude
%      copies and 50% (102/204) get m = 3 magnitude copies (never m = 0 or 5).
%
% 4) Copy-error count PMF (0..5 errors) & pairwise copy-error correlation:
%    - Under independent copy errors, the PMF P(K = k) is the histogram-weighted
%      average of conv(Binomial(m, p_m), Binomial(5-m, p_s)) (giving P(K >= 3)
%      ≈ 1.18e-3), and the average pairwise correlation rho between error
%      indicators of two copies of the same bit is ≈ 0.
% =========================================================================

% -------------------------------------------------------------------------
% Sanity Check on conv/pmf Machinery: m = 5 at p = 0.05 must equal B(0.05)
% -------------------------------------------------------------------------
B_fn = @(p) 10*(p.^3).*((1-p).^2) + 5*(p.^4).*(1-p) + p.^5;
p_test = 0.05;
pmf_5 = arrayfun(@(k) nchoosek(5, k) * p_test^k * (1 - p_test)^(5 - k), 0:5);
pmf_tot = conv(pmf_5, 1);
assert(abs(sum(pmf_tot(4:end)) - B_fn(p_test)) < 1e-15, 'conv/pmf sanity check failed!');

% -------------------------------------------------------------------------
% Simulate 16-QAM FS Coded Channel at Eb/N0 = 16 dB
% -------------------------------------------------------------------------
N = 256;
EbInfo = 1;
Ebc = EbInfo / 5;
nData = 204;
Rq = 32; Cq = 32;
EbNo_dB = 16;
M = 15000;   % 3,060,000 data bits

dataBits = randi([0 1], 1, nData * M);
[X, interlBits] = ofdm_coded_tx_fs(dataBits, 'qam16', EbInfo, N, Rq, Cq);
[Y, Hmat] = ofdm_freq_channel(X, EbInfo, EbNo_dB);

Z = Y ./ Hmat;
hardInterl = demap_symbols(Z(:).', 'qam16', Ebc);
deinterlHard = deinterleave(hardInterl, Rq, Cq);
decBits = rep_decode(deinterlHard, 'hard', 'blockwise', 'qam16');

% Raw coded-bit BER by class
interlMat = reshape(interlBits, 1024, M);
hardMat   = reshape(hardInterl, 1024, M);
rawErrMat = (hardMat ~= interlMat);

classIdx  = mod((1:1024).' - 1, 4);
isMagPos  = (classIdx == 1 | classIdx == 3);
isSignPos = (classIdx == 0 | classIdx == 2);

tagged = [repmat(1:nData, 1, 5), zeros(1, 4)];
interlTagged = interleave(tagged, Rq, Cq);
isActivePos = (interlTagged(:) > 0);

raw_ber_all  = mean(rawErrMat(isActivePos, :), 'all');
raw_ber_sign = mean(rawErrMat(isActivePos & isSignPos, :), 'all');
raw_ber_mag  = mean(rawErrMat(isActivePos & isMagPos, :), 'all');

% Copy-class histogram
magCountPerBit = zeros(1, nData);
for d = 1:nData
    copyClasses = mod(find(interlTagged == d) - 1, 4);
    magCountPerBit(d) = sum(copyClasses == 1 | copyClasses == 3);
end
histFrac = arrayfun(@(m) sum(magCountPerBit == m), 0:5) / nData;

% Independent-copy PMF prediction (K = 0..5 copy errors)
p_m = raw_ber_mag;
p_s = raw_ber_sign;
pmf_pred = zeros(1, 6);
for m = 0:5
    if histFrac(m + 1) > 0
        s = 5 - m;
        pmf_m = arrayfun(@(k) nchoosek(m, k) * (p_m^k) * ((1 - p_m)^(m - k)), 0:m);
        pmf_s = arrayfun(@(k) nchoosek(s, k) * (p_s^k) * ((1 - p_s)^(s - k)), 0:s);
        pmf_pred = pmf_pred + histFrac(m + 1) * conv(pmf_m, pmf_s);
    end
end

% Measured copy-error count distribution & pairwise copy-error correlation
codedBits = rep_encode(dataBits, 'blockwise', 'qam16');
codedMat = reshape(codedBits, 1024, M);
deintMat = reshape(deinterlHard, 1024, M);
errPayload = (codedMat(1:1020, :) ~= deintMat(1:1020, :));   % 1020 x M

% Reshape into (5 copies) x (nData * M data bits)
copyErrs = reshape(permute(reshape(errPayload, nData, 5, M), [2, 1, 3]), 5, nData * M);
errCounts = sum(copyErrs, 1);
pmf_meas = arrayfun(@(k) mean(errCounts == k), 0:5);

% Pairwise Pearson correlation across all 10 pairs of the 5 copies
R_corr = corrcoef(double(copyErrs.'));
offDiag = R_corr(triu(true(5), 1));
mean_pair_corr = mean(offDiag);

fprintf('=== Copy-Error Count PMF (0..5 Errors) & Correlation Test (16-QAM FS, 16 dB) ===\n');
fprintf('  k Errors | Indep PMF Pred | Measured PMF   | Meas / Pred\n');
fprintf('  ---------------------------------------------------------\n');
for k = 0:5
    fprintf('     %d     |   %.4e   |   %.4e   |    %.3f\n', ...
            k, pmf_pred(k + 1), pmf_meas(k + 1), pmf_meas(k + 1) / max(pmf_pred(k + 1), eps));
end
fprintf('  ---------------------------------------------------------\n');
fprintf('  P(K >= 3) Indep Pred = %.4e | Measured = %.4e (Ratio = %.3f)\n', ...
        sum(pmf_pred(4:6)), sum(pmf_meas(4:6)), sum(pmf_meas(4:6)) / sum(pmf_pred(4:6)));
fprintf('  Mean pairwise copy-error correlation rho = %+.5f (max |rho| = %.5f)\n', ...
        mean_pair_corr, max(abs(offDiag)));