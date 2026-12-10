function M_hat = hamming74_decode(R)
% HAMMING74_DECODE Vectorized syndrome decoder for systematic (7,4) Hamming code.
%   M_hat = hamming74_decode(R)
%
%   Parity-check matrix H = [P^T | I_3] (3 x 7):
%       Col 1 (m1): [1; 1; 1] -> decimal 7
%       Col 2 (m2): [1; 1; 0] -> decimal 6
%       Col 3 (m3): [1; 0; 1] -> decimal 5
%       Col 4 (m4): [0; 1; 1] -> decimal 3
%       Col 5 (p1): [1; 0; 0] -> decimal 4
%       Col 6 (p2): [0; 1; 0] -> decimal 2
%       Col 7 (p3): [0; 0; 1] -> decimal 1
%
%   Input:
%       R     - (N x 7) binary matrix of received 7-bit words
%   Output:
%       M_hat - (N x 4) binary matrix of decoded 4-bit messages

if ~ismatrix(R) || size(R, 2) ~= 7
    error('Input R must be an N-by-7 binary matrix');
end
if any(R(:) ~= 0 & R(:) ~= 1)
    error('Input R must contain only binary values (0 or 1)');
end

H = [1 1 1 0  1 0 0;
     1 1 0 1  0 1 0;
     1 0 1 1  0 0 1];

% Compute syndromes for all N rows at once: S is (N x 3)
S = mod(R * H.', 2);

% Convert each 3-bit syndrome [s1 s2 s3] to decimal 0..7
syndDec = S * [4; 2; 1];

% Lookup table indexed by (syndDec + 1) -> bit column 1..7 (0 = no error)
% syndDec:  0  1  2  3  4  5  6  7
errPosLut = [0, 7, 6, 4, 5, 3, 2, 1];
errCols = errPosLut(syndDec + 1).';

% Flip single-bit errors without a loop using sub2ind
R_corr = R;
errRows = find(errCols > 0);
if ~isempty(errRows)
    linIdx = sub2ind(size(R_corr), errRows, errCols(errRows));
    R_corr(linIdx) = 1 - R_corr(linIdx);
end

% Extract systematic message bits (first 4 columns)
M_hat = R_corr(:, 1:4);
end