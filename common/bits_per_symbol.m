function k = bits_per_symbol(scheme)
% BITS_PER_SYMBOL Returns the number of bits per symbol k for a given modulation scheme.

switch lower(char(scheme))
    case 'bpsk'
        k = 1;
    case 'qpsk'
        k = 2;
    case 'psk8'
        k = 3;
    case 'qam16'
        k = 4;
    otherwise
        error('Unknown modulation scheme: %s', char(scheme));
end
end