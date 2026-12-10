function [rxBits, Z] = ofdm_rx_eq(rx, Hmat, scheme, Eb, N, L)
% OFDM_RX_EQ Baseband OFDM receiver with cyclic-prefix removal, FFT, and
%            one-tap per-subcarrier zero-forcing equalization.
%   [rxBits, Z] = ofdm_rx_eq(rx, Hmat, scheme, Eb, N, L)
%
%   Design for reuse:
%       Accepts an (N x M) matrix Hmat of per-subcarrier channel gains, so the
%       same receiver handles block-flat fading (identical rows in Hmat, T3.5)
%       and frequency-selective fading (distinct per-subcarrier gains, T3.6).
%
%   Inputs:
%       rx     - Serialized 1-by-((N + L)*M) received waveform
%       Hmat   - (N x M) complex channel frequency response matrix
%       scheme - Modulation scheme ('bpsk', 'qpsk', 'psk8', 'qam16')
%       Eb     - Energy per information bit (> 0)
%       N      - Number of subcarriers per OFDM symbol
%       L      - Cyclic prefix length
%   Outputs:
%       rxBits - Recovered binary bit row vector
%       Z      - (N x M) equalized frequency-domain subcarrier matrix

blockLen = N + L;
if ~isrow(rx) || mod(length(rx), blockLen) ~= 0
    error('Input rx must be a row vector with length divisible by (N + L)');
end

M = length(rx) / blockLen;
if ~isequal(size(Hmat), [N, M])
    error('Hmat must be an N-by-M matrix matching the block count M of rx');
end

if any(Hmat(:) == 0)
    error('Zero channel gain detected in Hmat; cannot equalize');
end

y_mat = reshape(rx, blockLen, M);
y_no_cp = remove_cp(y_mat, L);
Y = ofdm_demod(y_no_cp);

% One-tap per-subcarrier zero-forcing equalization
Z = Y ./ Hmat;

rxSymbols = Z(:).';
rxBits = demap_symbols(rxSymbols, scheme, Eb);
end