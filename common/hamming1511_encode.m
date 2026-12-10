function C = hamming1511_encode(M)
% HAMMING1511_ENCODE Systematic (15,11) binary Hamming encoder.
%   C = hamming1511_encode(M)
%
%   Constructs parity-check matrix H = [A | I_4] (4 x 15) from all 15 nonzero
%   4-bit patterns (11 columns of weight >= 2 followed by the 4x4 identity),
%   and derives systematic generator G = [I_11 | A^T] (11 x 15).
%
%   Input:
%       M - (N x 11) binary matrix of 11-bit messages
%   Output:
%       C - (N x 15) binary matrix of 15-bit systematic codewords

if ~ismatrix(M) || size(M, 2) ~= 11
    error('Input M must be an N-by-11 binary matrix');
end
if any(M(:) ~= 0 & M(:) ~= 1)
    error('Input M must contain only binary values (0 or 1)');
end

persistent G_cached
if isempty(G_cached)
    allPatterns = dec2bin(1:15) - '0';          % 15 x 4 nonzero patterns
    w = sum(allPatterns, 2);
    A = allPatterns(w >= 2, :).';               % 4 x 11 parity submatrix
    G_cached = [eye(11), A.'];                  % 11 x 15 systematic G
end

C = mod(M * G_cached, 2);
end