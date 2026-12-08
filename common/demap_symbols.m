function bits = demap_symbols(y, scheme, Eb)
% DEMAP_SYMBOLS Generic hard-decision modulation demapper taking bit energy Eb.

k = bits_per_symbol(scheme);
Es = k * Eb;

switch lower(char(scheme))
    case 'bpsk'
        bits = bpsk_demapper(y);
    case 'qpsk'
        bits = qpsk_demapper(y);
    case 'psk8'
        bits = psk8_demapper(y);
    case 'qam16'
        bits = qam16_demapper(y, Es);
    otherwise
        error('Unknown modulation scheme: %s', char(scheme))
end
end