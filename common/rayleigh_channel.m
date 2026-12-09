function h = rayleigh_channel(sz)
% RAYLEIGH_CHANNEL Generates flat-fading Rayleigh complex channel gains.
%   h = rayleigh_channel(sz)
%
%   Input:
%       sz - Size specification:
%            * A positive integer scalar N -> returns a 1-by-N row vector
%              (avoiding accidental N-by-N matrix allocation).
%            * A size row vector of positive integers (e.g., [1, N] or [M, N])
%              -> returns an array of dimensions sz.
%
%   Output:
%       h  - Complex Gaussian array h = hI + 1j*hQ where hI, hQ ~ N(0, 1/2)
%            independently, so E[|h|^2] = 1, |h| is Rayleigh-distributed, and
%            angle(h) is uniformly distributed on (-pi, pi].

if isscalar(sz)
    sz = [1, sz];
end

if any(sz <= 0) || any(mod(sz, 1) ~= 0)
    error('Size entries must be positive integers');
end

h = sqrt(0.5) * (randn(sz) + 1j * randn(sz));
end