function [symbols] = qpsk_mapper(bits, Es)
% QPSK_MAPPER Gray-coded QPSK mapper.
%   Constellation mapping (b0 b1 -> I sign, Q sign):
%       00 -> -I, -Q
%       01 -> -I, +Q
%       10 -> +I, -Q
%       11 -> +I, +Q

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

I = zeros(1, size(M, 2));
Q = zeros(1, size(M, 2));

I(M(1, :) == 1) =  sqrt(Eb);
I(M(1, :) == 0) = -sqrt(Eb);

Q(M(2, :) == 1) =  sqrt(Eb);
Q(M(2, :) == 0) = -sqrt(Eb);

symbols = I + 1j * Q;
end