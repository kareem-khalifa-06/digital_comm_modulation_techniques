function [bits] = qpsk_alt_demapper(symbols)
% QPSK_ALT_DEMAPPER Hard-decision demapper for Figure 3 QPSK.
%   Decides b0 from real(symbols) >= 0, decides qBit = (imag(symbols) >= 0),
%   and recovers b1 = xor(b0, qBit).

b0 = double(real(symbols) >= 0);
qBit = double(imag(symbols) >= 0);
b1 = double(xor(b0, qBit));

bits = reshape([b0; b1], 1, []);
end