clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
rng(1);

% =========================================================================
% Predictions Before Running:
%
% 1) dec2bin(5) & dec2bin(0:15) - '0':
%    - dec2bin(5) returns the character array '101' (ASCII codes [49 48 49]).
%    - Subtracting ASCII '0' (48) turns '0' -> 0 and '1' -> 1 as numeric doubles.
%
% 2) Minimum Hamming distance d_min & error-handling capability:
%    - Because H has 7 distinct nonzero columns and every pair of columns is
%      linearly independent over GF(2) while 3 columns can sum to zero (e.g.,
%      col 1 [1;1;1] + col 2 [1;1;0] + col 7 [0;0;1] = [0;0;0]), the minimum
%      nonzero codeword weight is d_min = 3.
%    - Error-correction capability: t = floor((d_min - 1) / 2) = floor(2/2) = 1
%      single-bit error per 7-bit codeword.
%    - Pure error-detection capability: d_min - 1 = 2 bit errors per codeword.
%
% 3) Single-error & double-error test counts across all 16 codewords:
%    - Single errors (16 codewords * 7 positions = 112 cases): 112 / 112
%      decoded correctly (100% correction).
%    - Double errors (16 codewords * nchoosek(7,2) = 16 * 21 = 336 cases):
%      0 / 336 decoded correctly! Why? A double error produces a nonzero
%      syndrome equal to the XOR of two distinct columns of H, which is itself
%      another nonzero column of H. The decoder misinterprets that syndrome as
%      a single error in a third position and flips a 3rd bit, producing a
%      weight-3 error pattern (a different valid codeword) every single time.
% =========================================================================

% =========================================================================
% Guess for Part 4(b) ("Would you recommend Hamming(7,4) to lower BER at
% the same total information-bit energy Eb, ignoring transmit time?"):
%   - Over AWGN with hard-decision decoding, Hamming(7,4) splits the
%     information-bit energy Eb across 7 coded bits so each coded bit carries
%     only Ebc = (4/7)*Eb (-2.43 dB energy penalty per bit). While correcting
%     1 error changes the high-SNR BER slope from ~p to ~21*p^2 (so it DOES
%     win at moderate-to-high Eb/N0 above ~4-5 dB, unlike uncoded repetition),
%     at low Eb/N0 (< ~4 dB) the -2.43 dB energy split dominates and hard-decision
%     Hamming(7,4) yields a WORSE BER than uncoded BPSK!
% =========================================================================

% -------------------------------------------------------------------------
% Quick Check on dec2bin(5)
% -------------------------------------------------------------------------
fprintf('dec2bin(5) returns char array: ''%s'' (ASCII: [%s])\n\n', ...
        dec2bin(5), num2str(double(dec2bin(5))));

% -------------------------------------------------------------------------
% Step 1: Verify Generator G (4x7) and Parity-Check H (3x7) Orthogonality
% -------------------------------------------------------------------------
G = [1 0 0 0  1 1 1;
     0 1 0 0  1 1 0;
     0 0 1 0  1 0 1;
     0 0 0 1  0 1 1];

H = [1 1 1 0  1 0 0;
     1 1 0 1  0 1 0;
     1 0 1 1  0 0 1];

orthCheck = mod(G * H.', 2);
assert(all(orthCheck(:) == 0), 'G * H^T != 0 (mod 2)!');
fprintf('=== Step 1: G * H^T (mod 2) Orthogonality Check ===\n');
disp(orthCheck);

% -------------------------------------------------------------------------
% Step 2 & 3: Enumerate All 16 Codewords, Weights, and d_min
% -------------------------------------------------------------------------
M_all = dec2bin(0:15) - '0';          % 16 x 4 messages
C_all = hamming74_encode(M_all);      % 16 x 7 codewords
weights = sum(C_all, 2);              % Hamming weight of each codeword
d_min = min(weights(2:end));          % Minimum weight over 15 nonzero codewords

fprintf('=== Step 2 & 3: Complete Hamming(7,4) Codebook & Weights ===\n');
fprintf('Idx | Message (m1..m4) | Codeword (c1..c7) | Weight\n');
fprintf('-----------------------------------------------------\n');
for i = 1:16
    fprintf(' %2d |     %d %d %d %d      |   %d %d %d %d %d %d %d   |   %d\n', ...
            i - 1, M_all(i, :), C_all(i, :), weights(i));
end
fprintf('-----------------------------------------------------\n');
fprintf('Minimum nonzero codeword weight d_min = %d (Predicted: 3)\n\n', d_min);

% -------------------------------------------------------------------------
% Step 4: Exhaustive Single-Error (112) & Double-Error (336) Verification
% -------------------------------------------------------------------------
% Single-error test: 16 codewords x 7 single-bit error patterns = 112 cases
M_single = repmat(M_all, 7, 1);
C_single = repmat(C_all, 7, 1);
errPos1 = repelem((1:7).', 16, 1);
R_single = C_single;
idx1 = sub2ind(size(R_single), (1:112).', errPos1);
R_single(idx1) = 1 - R_single(idx1);

M_hat_single = hamming74_decode(R_single);
nPassSingle = sum(all(M_hat_single == M_single, 2));

% Double-error test: 16 codewords x 21 double-bit error pairs = 336 cases
pairs = nchoosek(1:7, 2);             % 21 x 2
M_double = repmat(M_all, 21, 1);
C_double = repmat(C_all, 21, 1);
R_double = C_double;
for p = 1:size(pairs, 1)
    rows = ((p - 1)*16 + 1) : (p*16);
    R_double(rows, pairs(p, 1)) = 1 - R_double(rows, pairs(p, 1));
    R_double(rows, pairs(p, 2)) = 1 - R_double(rows, pairs(p, 2));
end

M_hat_double = hamming74_decode(R_double);
nPassDouble = sum(all(M_hat_double == M_double, 2));

fprintf('=== Step 4: Exhaustive Single-Error & Double-Error Tests ===\n');
fprintf('  Single-error cases decoded correctly: %3d / 112 (Predicted: 112)\n', nPassSingle);
fprintf('  Double-error cases decoded correctly: %3d / 336 (Predicted:   0)\n\n', nPassDouble);

% -------------------------------------------------------------------------
% Step 5: Vectorized Throughput Benchmark (100,000 Random Messages)
% -------------------------------------------------------------------------
tic;
M_rand = randi([0 1], 1e5, 4);
C_rand = hamming74_encode(M_rand);
M_rec  = hamming74_decode(C_rand);
elapsed = toc;

assert(isequal(M_rec, M_rand), '1e5 random round-trip failed!');
fprintf('=== Step 5: Vectorized Round-Trip Benchmark (100,000 Messages) ===\n');
fprintf('  Exact round-trip match = %d | Elapsed time = %.4f s\n', ...
        isequal(M_rec, M_rand), elapsed);