function C = hamming74_encode(M)
% HAMMING74_ENCODE Systematic (7,4) binary Hamming encoder.
%   C = hamming74_encode(M)
%
%   Parity equations (for message m = [m1 m2 m3 m4]):
%       p1 = m1 XOR m2 XOR m3
%       p2 = m1 XOR m2 XOR m4
%       p3 = m1 XOR m3 XOR m4
%   Generator matrix G = [I_4 | P] (4 x 7):
%       G = [1 0 0 0  1 1 1;
%            0 1 0 0  1 1 0;
%            0 0 1 0  1 0 1;
%            0 0 0 1  0 1 1]
%
%   Input:
%       M - (N x 4) binary matrix of 4-bit messages
%   Output:
%       C - (N x 7) binary matrix of 7-bit systematic codewords

if ~ismatrix(M) || size(M, 2) ~= 4
    error('Input M must be an N-by-4 binary matrix');
end
if any(M(:) ~= 0 & M(:) ~= 1)
    error('Input M must contain only binary values (0 or 1)');
end

G = [1 0 0 0  1 1 1;
     0 1 0 0  1 1 0;
     0 0 1 0  1 0 1;
     0 0 0 1  0 1 1];

C = mod(M * G, 2);
end