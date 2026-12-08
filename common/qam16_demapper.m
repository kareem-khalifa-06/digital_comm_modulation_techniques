function [bits] = qam16_demapper(symbols, Es)
% QAM16_DEMAPPER Hard-decision Gray-coded 16-QAM demapper.
%   Slices I and Q at thresholds -2a, 0, +2a where a = sqrt(Es / 10).

if nargin < 2
    error('qam16_demapper requires Es as a second input argument');
end

if Es <= 0
    error('Invalid symbol energy');
end

a = sqrt(Es / 10);

I_norm = real(symbols) / a;
Q_norm = imag(symbols) / a;

b0 = double(I_norm >= 0);
b1 = double(abs(I_norm) < 2);

b2 = double(Q_norm >= 0);
b3 = double(abs(Q_norm) < 2);

bits = reshape([b0; b1; b2; b3], 1, []);
end