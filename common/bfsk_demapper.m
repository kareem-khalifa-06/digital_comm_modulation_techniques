function [bits] = bfsk_demapper(y)
% BFSK_DEMAPPER Coherent maximum-likelihood BFSK demapper.
%   Correlator outputs are z1 = real(y) (for bit 0) and z2 = imag(y) (for bit 1).
%   Picks bit 0 if z1 >= z2 (z1 - z2 >= 0), and bit 1 if z2 > z1 (z1 - z2 < 0).

z1 = real(y);
z2 = imag(y);

bits = double(z1 < z2);
end