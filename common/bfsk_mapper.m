function [symbols] = bfsk_mapper(bits, Eb)
% BFSK_MAPPER Coherent orthogonal BFSK signal-space mapper.
%   Coordinate representation: complex scalar x = z1 + 1j*z2, where z1 and z2
%   are the two orthonormal basis coordinates:
%       bit 0 -> (sqrt(Eb), 0)  =>  sqrt(Eb) + 0j
%       bit 1 -> (0, sqrt(Eb))  =>  0 + 1j*sqrt(Eb)
%   Using a complex scalar stores both 2-D real coordinates cleanly in a 1xN
%   vector so add_awgn(x, Eb, EbN0_dB) applies independent N(0, N0/2) noise to
%   each orthonormal correlator output and mean(abs(x).^2) equals Eb.

if Eb <= 0
    error('Invalid bit energy');
end

if any(bits ~= 0 & bits ~= 1)
    error('Bits must contain only 0s and 1s');
end

symbols = zeros(size(bits));
symbols(bits == 0) = sqrt(Eb);
symbols(bits == 1) = 1j * sqrt(Eb);
end