function rxBits = ofdm_rx_awgn(rx, scheme, Eb, N, L)
% OFDM_RX_AWGN Baseband OFDM receiver chain for AWGN (no channel equalization).
%   rxBits = ofdm_rx_awgn(rx, scheme, Eb, N, L)
%
%   Pipeline:
%       rx -> reshape((N + L) x M) -> remove_cp(L) -> ofdm_demod -> flatten -> demap_symbols
%   Inputs:
%       rx     - Serialized 1-by-((N + L)*M) received complex baseband samples
%       scheme - Modulation scheme ('bpsk', 'qpsk', 'psk8', 'qam16')
%       Eb     - Energy per information bit (must be > 0)
%       N      - Number of subcarriers (e.g., 256)
%       L      - Cyclic prefix length (e.g., 16)
%   Output:
%       rxBits - Recovered binary bit row vector

blockLen = N + L;
if mod(length(rx), blockLen) ~= 0
    error('Length of rx must be a multiple of (N + L)');
end

y_mat = reshape(rx, blockLen, []);
y_no_cp = remove_cp(y_mat, L);
Y = ofdm_demod(y_no_cp);
rxSymbols = Y(:).';
rxBits = demap_symbols(rxSymbols, scheme, Eb);
end