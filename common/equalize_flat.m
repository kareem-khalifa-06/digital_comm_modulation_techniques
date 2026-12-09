function z = equalize_flat(y, h)
% EQUALIZE_FLAT Single-tap zero-forcing flat-fading channel equalizer.
%   z = equalize_flat(y, h)
%
%   Inputs:
%       y - Received symbol array (y = h .* x + n)
%       h - Known complex flat-fading channel gains matching size(y)
%   Output:
%       z - Equalized symbol estimate z = y ./ h = x + n ./ h
%
%   Zero-division handling:
%       If any entry of h is exactly 0 (a zero-probability event for continuous
%       Gaussian draws, but possible in deterministic edge tests), dividing by
%       0 produces Inf/NaN. We check `any(h(:) == 0)` and throw an explicit
%       error so singular channels are caught immediately rather than silently
%       propagating NaNs.

if ~isequal(size(y), size(h))
    error('Size mismatch: y and h must have identical dimensions');
end

if any(h(:) == 0)
    error('Zero channel gain detected in h; cannot equalize');
end

z = y ./ h;
end