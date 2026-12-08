function [nErr, ber] = count_errors(txBits, rxBits)
% COUNT_ERRORS Computes the number of bit errors and Bit Error Rate (BER).

if length(txBits) ~= length(rxBits)
    error('Length mismatch');
end

nErr = sum(txBits ~= rxBits);
ber = nErr / length(txBits);
end