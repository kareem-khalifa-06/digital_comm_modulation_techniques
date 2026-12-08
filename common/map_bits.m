function symbols = map_bits(bits, scheme, Eb)
% MAP_BITS Generic modulation mapper taking bit energy Eb.

k = bits_per_symbol(scheme);
Es = k * Eb;

switch lower(char(scheme))
    case 'bpsk'
        symbols = bpsk_mapper(bits, Eb);
    case 'qpsk'
        symbols = qpsk_mapper(bits, Es);
    case 'psk8'
        symbols = psk8_mapper(bits, Es);
    case 'qam16'
        symbols = qam16_mapper(bits, Es);
    otherwise
        error('Unknown modulation scheme: %s', char(scheme))
end
end