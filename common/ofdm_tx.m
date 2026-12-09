function tx = ofdm_tx(bits, scheme, Eb, N, L)
% OFDM_TX Baseband OFDM transmitter chain.
%   tx = ofdm_tx(bits, scheme, Eb, N, L)
%
%   Pipeline:
%       bits -> map_bits -> reshape(N x M) -> ofdm_mod -> add_cp(L) -> flatten row
%   Inputs:
%       bits   - Row vector of binary bits (length must be a multiple of N * k)
%       scheme - Modulation scheme ('bpsk', 'qpsk', 'psk8', 'qam16')
%       Eb     - Energy per information bit (must be > 0)
%       N      - Number of subcarriers (e.g., 256)
%       L      - Cyclic prefix length (e.g., 16)
%   Output:
%       tx     - Serialized 1-by-((N + L)*M) complex baseband OFDM waveform

k = bits_per_symbol(scheme);
bitsPerOfdmSym = N * k;

if mod(length(bits), bitsPerOfdmSym) ~= 0
    error('Length of bits must be a multiple of N * bits_per_symbol(scheme)');
end

symbols = map_bits(bits, scheme, Eb);
X = reshape(symbols, N, []);
x = ofdm_mod(X);
x_cp = add_cp(x, L);
tx = x_cp(:).';
end