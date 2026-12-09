function x = ofdm_mod(X)
% OFDM_MOD Baseband OFDM modulator via N-point IFFT with sqrt(N) power scaling.
%   x = ofdm_mod(X)
%
%   Input:
%       X - (N x M) matrix of frequency-domain subcarrier symbols, where N is
%           the number of subcarriers (e.g., 256) and M is the number of OFDM
%           symbols (one column per OFDM symbol).
%   Output:
%       x - (N x M) matrix of time-domain OFDM samples.
%
%   Why sqrt(N) scaling is included:
%       MATLAB's ifft(X, N, 1) divides by N, which reduces average time-domain
%       symbol power to E[|x|^2] = E[|X|^2] / N. Multiplying by sqrt(N) makes
%       the IFFT unitary so that time-domain average symbol power equals the
%       frequency-domain subcarrier symbol energy: E[|x|^2] = E[|X|^2] = Es.
%       This allows add_awgn(x(:).', Eb, EbN0_dB) to add noise at the exact
%       desired Eb/N0 without any SNR offset.

if ~ismatrix(X) || isempty(X)
    error('Input X must be a non-empty 2-D matrix (N subcarriers x M OFDM symbols)');
end

N = size(X, 1);
x = sqrt(N) * ifft(X, N, 1);
end