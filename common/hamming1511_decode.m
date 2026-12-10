function M_hat = hamming1511_decode(R)
% HAMMING1511_DECODE Vectorized syndrome decoder for systematic (15,11) Hamming code.
%   M_hat = hamming1511_decode(R)
%
%   Builds parity-check matrix H = [A | I_4] (4 x 15) programmatically and
%   derives the 16-entry syndrome-to-column lookup table directly from H.
%
%   Input:
%       R     - (N x 15) binary matrix of received 15-bit words
%   Output:
%       M_hat - (N x 11) binary matrix of decoded 11-bit messages

if ~ismatrix(R) || size(R, 2) ~= 15
    error('Input R must be an N-by-15 binary matrix');
end
if any(R(:) ~= 0 & R(:) ~= 1)
    error('Input R must contain only binary values (0 or 1)');
end

persistent H_cached errPosLut
if isempty(H_cached)
    allPatterns = dec2bin(1:15) - '0';          % 15 x 4 nonzero patterns
    w = sum(allPatterns, 2);
    A = allPatterns(w >= 2, :).';               % 4 x 11
    H_cached = [A, eye(4)];                     % 4 x 15 systematic H
    
    % Build lookup table indexed by (syndDec + 1) -> column 1..15 (0 = no error)
    errPosLut = zeros(1, 16);
    colDec = [8, 4, 2, 1] * H_cached;           % 1 x 15 decimal value of each column
    errPosLut(colDec + 1) = 1:15;
end

% Compute syndromes for all N rows at once: S is (N x 4)
S = mod(R * H_cached.', 2);

% Convert each 4-bit syndrome to decimal 0..15 and look up error column
syndDec = S * [8; 4; 2; 1];
errCols = errPosLut(syndDec + 1).';

% Flip single-bit errors without a loop using sub2ind
R_corr = R;
errRows = find(errCols > 0);
if ~isempty(errRows)
    linIdx = sub2ind(size(R_corr), errRows, errCols(errRows));
    R_corr(linIdx) = 1 - R_corr(linIdx);
end

% Extract systematic message bits (first 11 columns)
M_hat = R_corr(:, 1:11);
end