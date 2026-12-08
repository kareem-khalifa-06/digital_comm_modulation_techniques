function [symbols] = qam16_mapper(bits, Es)
% QAM16_MAPPER Gray-coded 16-QAM mapper.
%   Bits (b0 b1 -> I level, b2 b3 -> Q level):
%       00 -> -3a
%       01 -> -1a
%       11 -> +1a
%       10 -> +3a
%   where a = sqrt(Es / 10) = sqrt(0.4 * Eb) so E[|symbols|^2] = Es.

if Es <= 0
    error('Invalid symbol energy');
end

if any(bits ~= 0 & bits ~= 1)
    error('Invalid bit value');
end

if mod(length(bits), 4) ~= 0
    error('Length must be multiples of 4');
end

a = sqrt(Es / 10);
M = reshape(bits, 4, []);
numSyms = size(M, 2);

I = zeros(1, numSyms);
Q = zeros(1, numSyms);

I(M(1,:) == 0 & M(2,:) == 0) = -3 * a;
I(M(1,:) == 0 & M(2,:) == 1) = -1 * a;
I(M(1,:) == 1 & M(2,:) == 1) =  1 * a;
I(M(1,:) == 1 & M(2,:) == 0) =  3 * a;

Q(M(3,:) == 0 & M(4,:) == 0) = -3 * a;
Q(M(3,:) == 0 & M(4,:) == 1) = -1 * a;
Q(M(3,:) == 1 & M(4,:) == 1) =  1 * a;
Q(M(3,:) == 1 & M(4,:) == 0) =  3 * a;

symbols = I + 1j * Q;
end