function [bits] = bpsk_demapper(symbols)
% BPSK_DEMAPPER Demaps received BPSK symbols into binary bits (0s and 1s).
%   Uses a decision threshold of 0 on the real (in-phase) component.

yth = 0;
bits = double(real(symbols) >= yth);
end