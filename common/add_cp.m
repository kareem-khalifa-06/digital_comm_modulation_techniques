function y = add_cp(x, L)
% ADD_CP Prepends a cyclic prefix of length L to each OFDM symbol column.
%   y = add_cp(x, L)
%
%   Inputs:
%       x - (N x M) matrix of time-domain OFDM symbols (N samples per column)
%       L - Cyclic prefix length (integer >= 0 and < N)
%   Output:
%       y - ((N + L) x M) matrix with the last L rows of x copied to the top

if ~ismatrix(x) || isempty(x)
    error('Input x must be a non-empty 2-D matrix (N x M)');
end

N = size(x, 1);

if ~isscalar(L) || mod(L, 1) ~= 0 || L < 0 || L >= N
    error('CP length L must be an integer satisfying 0 <= L < size(x, 1)');
end

if L == 0
    y = x;
else
    cp = x(end - L + 1 : end, :);
    y = [cp; x];
end
end