function [rx, Hmat] = ofdm_flat_channel(tx, N, L)
% OFDM_FLAT_CHANNEL Applies quasi-static block-flat Rayleigh fading to OFDM stream.
%   [rx, Hmat] = ofdm_flat_channel(tx, N, L)
%
%   Modeling decision:
%       One independent complex Rayleigh gain h[m] (E[|h|^2] = 1) is drawn per
%       OFDM symbol m = 1..M and held constant across all (N + L) time samples
%       of that OFDM symbol. Every subcarrier of block m experiences the exact
%       same gain h[m], representing frequency-flat fading across the entire
%       OFDM signal bandwidth.
%
%   Inputs:
%       tx - Serialized 1-by-((N + L)*M) transmit OFDM waveform
%       N  - Number of subcarriers per OFDM symbol
%       L  - Cyclic prefix length
%   Outputs:
%       rx   - Faded 1-by-((N + L)*M) waveform (before AWGN)
%       Hmat - (N x M) matrix of per-subcarrier channel gains (h repeated down rows)

blockLen = N + L;
if ~isrow(tx) || mod(length(tx), blockLen) ~= 0
    error('Input tx must be a row vector with length divisible by (N + L)');
end

M = length(tx) / blockLen;
h = rayleigh_channel([1, M]);

% Stretch each block gain across all (N + L) time samples in that block
h_samples = repelem(h, 1, blockLen);
rx = h_samples .* tx;

% Build (N x M) frequency-domain gain matrix for reuse in ofdm_rx_eq
Hmat = repmat(h, N, 1);
end