function [symbols] = qpsk_alt_mapper(bits, Es)
% QPSK_ALT_MAPPER Alternative (non-Gray) QPSK mapper (Figure 3).
%   Constellation mapping (b0 b1 -> I sign, Q sign):
%       00 -> -I, -Q
%       01 -> -I, +Q
%       11 -> +I, -Q
%       10 -> +I, +Q
%   Here I sign is controlled by b0 (0 -> -1, 1 -> +1), and Q sign is
%   controlled by xor(b0, b1) (0 -> -1, 1 -> +1).

if Es <= 0
    error('Invalid symbol energy');
end

if any(bits ~= 0 & bits ~= 1)
    error('Invalid bit values: bits must contain only 0s and 1s');
end

if mod(length(bits), 2) ~= 0
    error('Bit vector length must be even');
end

Eb = Es / 2;
M = reshape(bits, 2, []);
b0 = M(1, :);
b1 = M(2, :);

I = sqrt(Eb) * (2 * b0 - 1);
Q = sqrt(Eb) * (2 * double(xor(b0, b1)) - 1);

symbols = I + 1j * Q;
end