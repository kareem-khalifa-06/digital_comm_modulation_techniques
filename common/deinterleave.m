function v = deinterleave(y, R, C)
% DEINTERLEAVE Exact inverse of block interleaver (writes column-by-column into R x C, reads row-by-row).
%   v = deinterleave(y, R, C)
%
%   Operation per block of B = R * C elements:
%       1) Fills an (R x C) matrix column by column: M = reshape(block, R, C)
%       2) Reads out row by row: M.'(:).'
%
%   Inputs:
%       y - Interleaved row vector whose length is a positive multiple of R * C
%       R - Number of rows in the interleaver matrix (positive integer)
%       C - Number of columns in the interleaver matrix (positive integer)
%   Output:
%       v - Deinterleaved row vector of the same size as y

if ~isrow(y) || isempty(y)
    error('Input y must be a non-empty row vector');
end

if ~isscalar(R) || ~isscalar(C) || R <= 0 || C <= 0 || mod(R, 1) ~= 0 || mod(C, 1) ~= 0
    error('Dimensions R and C must be positive integers');
end

B = R * C;
if mod(length(y), B) ~= 0
    error('Length of y (%d) must be a multiple of R * C (%d)', length(y), B);
end

numBlocks = length(y) / B;
blocks = reshape(y, B, numBlocks);
outBlocks = zeros(B, numBlocks, 'like', y);

for b = 1:numBlocks
    M = reshape(blocks(:, b), R, C);      % Fill R x C matrix column-by-column
    Mt = M.';                             % Read row-by-row
    outBlocks(:, b) = Mt(:);
end

v = outBlocks(:).';
end