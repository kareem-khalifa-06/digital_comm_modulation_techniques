clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
rng(1);

% =========================================================================
% Predictions Before Running (Hamming(15,11) Algebraic & Theory Checks):
%
% 1) Minimum distance d_min & number of weight-3 codewords A_3:
%    - All 15 columns of H are distinct and nonzero, so no codeword has
%      weight 1 or 2 -> d_min = 3 (t = 1 error corrected, 2 detected).
%    - Every pair of columns (nchoosek(15, 2) = 105 pairs) sums to a unique
%      3rd column of H, and each weight-3 codeword contains 3 such pairs, so
%      A_3 = nchoosek(15, 2) / 3 = 105 / 3 = 35 weight-3 codewords!
%
% 2) Single-error (30,720) & double-error (215,040) exhaustive test counts:
%    - Single errors (2048 codewords * 15 positions = 30,720): 30,720 / 30,720
%      decoded correctly.
%    - Double errors (2048 codewords * nchoosek(15, 2) = 2048 * 105 = 215,040):
%      0 / 215,040 decoded correctly (same mechanism as (7,4): XOR of two
%      distinct columns of H equals a third column, causing miscorrection).
%
% 3) Leading-order high-SNR coefficient c_2 (integer check):
%    - Each of the nchoosek(15, 2) = 105 weight-2 error patterns is
%      miscorrected into a weight-3 codeword in the 15-bit received word.
%    - Across all 35 weight-3 codewords (each hit 3 times among the 105
%      double-error patterns), each bit position is 1 in (35 * 3) / 15 = 7
%      weight-3 codewords, so the 11 systematic message positions carry
%      11 * 7 = 77 ones per pass -> 3 * 77 = 231 total message-bit errors
%      across the 105 double-error patterns.
%    - Dividing by k = 11 message bits per word gives exact integer:
%      c_2 = 231 / 11 = 21.0000 -> ber_approx = 21 * p^2!
% =========================================================================

% -------------------------------------------------------------------------
% Step 1: Programmatic H & G Construction and Orthogonality Check
% -------------------------------------------------------------------------
allPatterns = dec2bin(1:15) - '0';
w = sum(allPatterns, 2);
A = allPatterns(w >= 2, :).';
H = [A, eye(4)];
G = [eye(11), A.'];

orthCheck = mod(G * H.', 2);
assert(all(orthCheck(:) == 0), 'G * H^T != 0 (mod 2)!');
fprintf('=== Step 1: Hamming(15,11) G * H^T (mod 2) Orthogonality Check ===\n');
fprintf('  Max entry of mod(G * H^T, 2) = %d (Exact Zero Matrix)\n\n', max(orthCheck(:)));

% -------------------------------------------------------------------------
% Step 2: Enumerate All 2048 Codewords & Weight Distribution
% -------------------------------------------------------------------------
M_all = dec2bin(0:2047) - '0';
C_all = hamming1511_encode(M_all);
weights = sum(C_all, 2);
d_min = min(weights(2:end));

fprintf('=== Step 2: Hamming(15,11) Complete Weight Distribution (2048 Codewords) ===\n');
fprintf('Weight w | Count A_w\n');
fprintf('--------------------\n');
for wt = 0:15
    cnt = sum(weights == wt);
    if cnt > 0
        fprintf('   %2d    |   %4d\n', wt, cnt);
    end
end
fprintf('--------------------\n');
fprintf('Minimum nonzero codeword weight d_min = %d | Weight-3 count A_3 = %d (Predicted: 35)\n\n', ...
        d_min, sum(weights == 3));

% -------------------------------------------------------------------------
% Step 3: Exhaustive Single-Error (30,720) & Double-Error (215,040) Tests
% -------------------------------------------------------------------------
M_single = repmat(M_all, 15, 1);
C_single = repmat(C_all, 15, 1);
errPos1 = repelem((1:15).', 2048, 1);
R_single = C_single;
R_single(sub2ind(size(R_single), (1:30720).', errPos1)) = ...
    1 - R_single(sub2ind(size(R_single), (1:30720).', errPos1));
nPassSingle = sum(all(hamming1511_decode(R_single) == M_single, 2));

pairs = nchoosek(1:15, 2);   % 105 x 2
M_double = repmat(M_all, 105, 1);
C_double = repmat(C_all, 105, 1);
R_double = C_double;
for p = 1:size(pairs, 1)
    rows = ((p - 1)*2048 + 1) : (p*2048);
    R_double(rows, pairs(p, 1)) = 1 - R_double(rows, pairs(p, 1));
    R_double(rows, pairs(p, 2)) = 1 - R_double(rows, pairs(p, 2));
end
nPassDouble = sum(all(hamming1511_decode(R_double) == M_double, 2));

fprintf('=== Step 3: Exhaustive Single-Error & Double-Error Tests ===\n');
fprintf('  Single-error cases decoded correctly: %5d /  30,720 (Predicted: 30,720)\n', nPassSingle);
fprintf('  Double-error cases decoded correctly: %5d / 215,040 (Predicted:      0)\n\n', nPassDouble);

% -------------------------------------------------------------------------
% Step 4: Vectorized Round-Trip Speed Benchmark (100,000 Messages)
% -------------------------------------------------------------------------
tic;
M_rand = randi([0 1], 1e5, 11);
C_rand = hamming1511_encode(M_rand);
M_rec  = hamming1511_decode(C_rand);
elapsed = toc;
assert(isequal(M_rec, M_rand), '1e5 random round-trip failed!');
fprintf('=== Step 4: Vectorized Round-Trip Benchmark (100,000 Messages) ===\n');
fprintf('  Exact round-trip match = %d | Elapsed time = %.4f s\n\n', isequal(M_rec, M_rand), elapsed);

% -------------------------------------------------------------------------
% Step 5: Exact Theory Enumeration (2^15 = 32,768 Error Patterns) & c_2 Check
% -------------------------------------------------------------------------
[ber_ex, ber_ap, pw_ex] = hamming_ber_theory(0:1:10, 15, 11, @hamming1511_decode);
p_10dB = q_func(sqrt(2 * (11/15) * 10^(10/10)));
c2_num = ber_ap(end) / (p_10dB^2);
fprintf('=== Step 5: Exact Theory & Leading-Order Coefficient c_2 Check ===\n');
fprintf('  Computed c_2 = %.4f (Predicted integer: 21)\n', c2_num);
fprintf('  At 10 dB: Exact BER = %.4e | 21*p^2 = %.4e | Word Err Pw = %.4e\n', ...
        ber_ex(end), ber_ap(end), pw_ex(end));