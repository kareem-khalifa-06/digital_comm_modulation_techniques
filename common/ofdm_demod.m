function Y = ofdm_demod(x)
% OFDM_DEMOD Baseband OFDM demodulator (exact inverse of ofdm_mod).
%   Y = ofdm_demod(x)
%
%   Input:
%       x - (N x M) matrix of received time-domain OFDM blocks (N samples per
%           OFDM symbol, M OFDM symbols).
%   Output:
%       Y - (N x M) matrix of frequency-domain received subcarrier symbols,
%           computed as fft(x, N, 1) / sqrt(N).

if ~ismatrix(x) || isempty(x)
    error('Input x must be a non-empty 2-D matrix (N samples x M OFDM symbols)');
end

N = size(x, 1);
Y = fft(x, N, 1) / sqrt(N);
end