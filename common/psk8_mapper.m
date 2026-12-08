function [symbols] = psk8_mapper(bits, Es)
% PSK8_MAPPER Gray-coded 8-PSK mapper.
%
% Constellation order (counter-clockwise from 0 deg, angle_k = k * pi/4):
%   k = 0 (  0 deg) -> 000
%   k = 1 ( 45 deg) -> 001
%   k = 2 ( 90 deg) -> 011
%   k = 3 (135 deg) -> 010
%   k = 4 (180 deg) -> 110
%   k = 5 (225 deg) -> 111
%   k = 6 (270 deg) -> 101
%   k = 7 (315 deg) -> 100
%
% Lookup design decision:
%   - Mapper needs: binary value (0..7) -> constellation index k (0..7).
%     Array `bin2k(dec + 1) = k` serves the mapper: [0 1 3 2 7 6 4 5].
%   - Demapper needs: sector index k (0..7) -> 3-bit triple.
%     Matrix `k2bits(k + 1, :)` serves the demapper.

if Es <= 0
    error('Invalid symbol energy');
end

if any(bits ~= 0 & bits ~= 1)
    error('Bits must contain only 0s and 1s');
end

if mod(length(bits), 3) ~= 0
    error('Bit vector length must be a multiple of 3');
end

M = reshape(bits, 3, []);
dec = 4 * M(1, :) + 2 * M(2, :) + M(3, :);

% Lookup table mapping decimal bit triple (0..7) to point index k (0..7)
bin2k = [0 1 3 2 7 6 4 5];
k = bin2k(dec + 1);

symbols = sqrt(Es) * exp(1j * k * (pi / 4));
end