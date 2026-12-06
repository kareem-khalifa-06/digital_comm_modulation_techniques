function [symbols] = bpsk_mapper(bits, Eb)
% BPSK_MAPPER Maps binary bits (0, 1) to BPSK symbols (-sqrt(Eb), +sqrt(Eb)).

if Eb <= 0
    error('Invalid bit energy');
end

if any(bits ~= 0 & bits ~= 1)
    error('bits should contain only 0s and 1s');
end

symbols = zeros(size(bits));
symbols(bits == 1) = sqrt(Eb);
symbols(bits == 0) = -sqrt(Eb);
end
