function h = rayleigh_channel(sz)
% RAYLEIGH_CHANNEL Generates flat-fading Rayleigh complex channel gains.
%   h = rayleigh_channel(sz)
%
%   Input:
%       sz - Size specification accepted by randn:
%            * A positive integer scalar N -> returns an N-by-N matrix
%              (matching MATLAB's randn(N) convention).
%            * A size row vector of positive integers (e.g., [1, N] or [M, N])
%              -> returns an array of dimensions sz.
%
%   Output:
%       h  - Complex Gaussian array h = hI + 1j*hQ where hI and hQ are
%            independent zero-mean Gaussians with variance 1/2 each, so:
%            * E[|h|^2] = 1 (unit average channel power gain)
%            * |h| follows a Rayleigh distribution with PDF f(r) = 2r*exp(-r^2)
%            * angle(h) is uniformly distributed on (-pi, pi]

if isscalar(sz)
    if sz <= 0 || mod(sz, 1) ~= 0
        error('Scalar size must be a positive integer');
    end
    h = sqrt(0.5) * (randn(sz) + 1j * randn(sz));
else
    if any(sz <= 0) || any(mod(sz, 1) ~= 0)
        error('Size vector entries must be positive integers');
    end
    h = sqrt(0.5) * (randn(sz) + 1j * randn(sz));
end
end