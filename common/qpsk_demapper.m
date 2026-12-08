function [bits] = qpsk_demapper(symbols)
% QPSK_DEMAPPER Hard-decision Gray-coded QPSK demapper.
%   Decides b0 from real(symbols) >= 0 and b1 from imag(symbols) >= 0.

bI = double(real(symbols) >= 0);
bQ = double(imag(symbols) >= 0);

bits = reshape([bI; bQ], 1, []);
end