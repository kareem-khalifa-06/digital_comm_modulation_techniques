function [Y, Hmat] = ofdm_freq_channel(X, Eb, EbN0_dB)
% OFDM_FREQ_CHANNEL Frequency-domain independent Rayleigh fading + AWGN channel.
%   [Y, Hmat] = ofdm_freq_channel(X, Eb, EbN0_dB)
%
%   Modeling decisions:
%       1) Independent per-subcarrier, per-symbol Rayleigh gains:
%          Each subcarrier k and OFDM symbol m draws an independent complex
%          Rayleigh gain Hmat(k, m) ~ CN(0, 1) (E[|H|^2] = 1) directly in the
%          frequency domain: Y[k, m] = H[k, m] * X[k, m] + W[k, m], matching the
%          project specification for independent subcarrier fading.
%       2) Direct frequency-domain noise injection:
%          T3.3 proved that when the cyclic prefix covers the channel memory,
%          time-domain convolution reduces identically to per-subcarrier
%          multiplication Y = H .* X, and T3.4 proved that the unitary FFT
%          preserves complex AWGN variance N0 per subcarrier. Thus add_awgn
%          applies complex Gaussian noise of variance N0 directly to Hmat .* X.
%
%   Inputs:
%       X       - (N x M) matrix of transmitted frequency-domain symbols
%       Eb      - Energy per information bit (> 0)
%       EbN0_dB - Bit energy-to-noise PSD ratio in dB
%   Outputs:
%       Y       - (N x M) received frequency-domain matrix
%       Hmat    - (N x M) complex Rayleigh channel gain matrix

if ~ismatrix(X) || isempty(X)
    error('Input X must be a non-empty 2-D matrix (N subcarriers x M OFDM symbols)');
end

Hmat = rayleigh_channel(size(X));
if ~isequal(size(Hmat), size(X))
    error('Channel matrix Hmat size mismatch with input symbol matrix X');
end

Y = add_awgn(Hmat .* X, Eb, EbN0_dB);
end