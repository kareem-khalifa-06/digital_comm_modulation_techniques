function x = remove_cp(y, L)
% REMOVE_CP Strips the first L cyclic-prefix samples from each OFDM symbol column.
%   x = remove_cp(y, L)
%
%   Inputs:
%       y - ((N + L) x M) matrix of received time-domain OFDM blocks
%       L - Cyclic prefix length (integer >= 0 and < N)
%   Output:
%       x - (N x M) matrix of time-domain OFDM symbols with CP removed

if ~ismatrix(y) || isempty(y)
    error('Input y must be a non-empty 2-D matrix ((N+L) x M)');
end

totalRows = size(y, 1);

if ~isscalar(L) || mod(L, 1) ~= 0 || L < 0
    error('CP length L must be a non-negative integer');
end

N = totalRows - L;
if N <= 0 || L >= N
    error('CP length L must satisfy 0 <= L < N (where N = size(y, 1) - L)');
end

x = y(L + 1 : end, :);
end