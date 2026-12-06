function [nErr, BER] = count_errors(txBits,rxBits)
if (length(txBits)~=length(rxBits)) 
    error('Length Mismatch')
end
nErr=sum(rxBits~=txBits) 
BER = nErr/length(rxBits)
end
