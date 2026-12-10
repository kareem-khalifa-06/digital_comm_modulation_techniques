clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
rng(1);

% =========================================================================
% Predictions Before Running:
%
% 1) Index test on interleave(1:256, 16, 16) (R = 16, C = 16):
%    - Row 1 of the 16 x 16 matrix holds 1:16, row 2 holds 17:32, ..., row 16
%      holds 241:256. Reading down column 1 yields:
%        First 5 outputs: [1, 17, 33, 49, 65].
%    - Input element 1 sits at output index 1; input element 2 (column 2, row 1)
%      sits at output index R + 1 = 17 -> spacing = 17 - 1 = 16 (= R).
%
% 2) Spacing of originally adjacent elements across all three sizes (R x C):
%    - 16 x 16 (R = 16, C = 16): spacing = R = 16.
%    - 32 x 32 (R = 32, C = 32): spacing = R = 32.
%    - 32 x 16 (R = 32, C = 16): spacing = R = 32.
%    - General rule: When writing row-by-row into an R x C matrix and reading
%      column-by-column, two elements adjacent along a row move to adjacent
%      columns in the same row, so they are separated by one full column height:
%      spacing = R (the number of rows, NOT C).
%
% 3) Burst test (8 consecutive errors injected in interleaved stream, R = 16, C = 16):
%    - Within a single 256-bit block, a burst of 8 consecutive channel errors
%      (length <= R = 16) lands in 8 consecutive rows of the R x C matrix
%      (either down one column or wrapping from bottom of column j to top of
%      column j + 1). Reading row-by-row places them in distinct rows separated
%      by at least C = 16 positions (specifically spacing = C = 16 within one
%      column, or C - 1 = 15 across a column-to-column wrap).
%    - Block-boundary caveat: Because each R * C block is interleaved
%      independently, if a burst straddles the boundary between block m and
%      block m + 1 (e.g., end of block 1 and start of block 2), the tail of
%      block 1 maps near index 256 while the head of block 2 maps near index 257,
%      leaving adjacent errors right at the block seam!
% =========================================================================

% =========================================================================
% T3.8 Repetition Layout Pick (Rate-1/5 Repetition Code):
%   Pick: Repeat EACH coded bit 5 times CONSECUTIVELY in the pre-interleaver
%   bit stream: [b1 b1 b1 b1 b1, b2 b2 b2 b2 b2, ...], followed by interleaving.
%   Why this layout works cleanly with the block interleaver:
%     - Because the R x C interleaver spaces consecutive input bits by R
%       positions (R = 16 for BPSK 16x16, R = 32 for 16-QAM 32x32), consecutive
%       repetition copies [bi bi bi bi bi] are automatically scattered across
%       5 distinct subcarriers separated by R positions:
%         * In BPSK (R = 16): copies land at subcarriers k, k+16, k+32, k+48, k+64
%           (5 independent subcarriers in T3.6).
%         * In 16-QAM (R = 32, 4 bits/subcarrier): consecutive copies sit 32 bits
%           = 8 QAM symbols apart, landing on 5 completely distinct subcarriers
%           k, k+8, k+16, k+24, k+32 (whereas un-interleaved consecutive bits
%           would pile 4 of the 5 copies into the SAME 16-QAM subcarrier!).
%     - Conversely, repeating the whole 51-bit block 5 times [B, B, B, B, B]
%       before interleaving would place copies 51 bits apart (which is nearly
%       3*R + 3, a fixed offset that in 16-QAM 32x32 can align copies onto the
%       same column/subcarrier modulo 32). Consecutive bit repetition + R x C
%       block interleaving guarantees maximally separated subcarriers in both
%       BPSK and 16-QAM.
% =========================================================================

% -------------------------------------------------------------------------
% Step 3: Tiny Visual Example (R = 3, C = 4)
% -------------------------------------------------------------------------
v_vis = 1:12;
M_vis = reshape(v_vis, 4, 3).';   % 3 x 4 matrix written row-by-row
y_vis = interleave(v_vis, 3, 4);
v_vis_rec = deinterleave(y_vis, 3, 4);

fprintf('=== Visual Demo: R = 3, C = 4 ===\n');
fprintf('Input stream (1:12):  %s\n', num2str(v_vis));
fprintf('3x4 Matrix (written row-by-row):\n');
disp(M_vis);
fprintf('Interleaved output (read col-by-col): %s\n', num2str(y_vis));
fprintf('Deinterleaved round-trip exact:       %d\n\n', isequal(v_vis_rec, v_vis));

% -------------------------------------------------------------------------
% Step 1 & 2: Index Spacing & Multi-Block Round-Trip Tests
% -------------------------------------------------------------------------
configs = [
    16, 16;   % BPSK (256 bits/OFDM symbol)
    32, 32;   % 16-QAM (1024 bits/OFDM symbol)
    32, 16    % QPSK (512 bits/OFDM symbol)
];

fprintf('=== Index Spacing & 3-Block Round-Trip Verification ===\n');
for idx = 1:size(configs, 1)
    R = configs(idx, 1);
    C = configs(idx, 2);
    B = R * C;
    
    y_idx = interleave(1:B, R, C);
    pos1 = find(y_idx == 1);
    pos2 = find(y_idx == 2);
    spacing = pos2 - pos1;
    
    % 3-block random round-trip check
    v_3blk = randi([0 1], 1, 3 * B);
    y_3blk = interleave(v_3blk, R, C);
    v_rec  = deinterleave(y_3blk, R, C);
    rt_ok  = isequal(v_rec, v_3blk);
    
    fprintf('R = %2d, C = %2d (B = %4d) | First 5: [%s] | Spacing(1->2) = %2d (Pred R = %2d) | 3-Blk Round-Trip = %d\n', ...
            R, C, B, num2str(y_idx(1:5)), spacing, R, rt_ok);
end
fprintf('\n');

% -------------------------------------------------------------------------
% Step 1 (Burst Test): 8 Consecutive Errors Inside a 16x16 Block
% -------------------------------------------------------------------------
R_b = 16; C_b = 16; B_b = R_b * C_b;
v_clean = zeros(1, B_b);
y_clean = interleave(v_clean, R_b, C_b);

% Inject 8 consecutive errors starting at interleaved index 10 (inside col 1)
y_burst = y_clean;
y_burst(10:17) = 1;
v_deint = deinterleave(y_burst, R_b, C_b);

errPos = find(v_deint == 1);
minSpacing = min(diff(errPos));

fprintf('=== Burst Error Dispersion Test (8 consecutive errors in 16x16 block) ===\n');
fprintf('  Deinterleaved error indices: [%s]\n', num2str(errPos));
fprintf('  Minimum spacing after deinterleaving = %d (Predicted >= C-1 = 15, R = 16 within col)\n', minSpacing);