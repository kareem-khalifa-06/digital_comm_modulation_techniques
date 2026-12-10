function y = interleave(v, R, C)
% INTERLEAVE Block interleaver (writes row-by-row into R x C, reads column-by-column).
%   y = interleave(v, R, C)
%
%   Operation per block of B = R * C elements:
%       1) Fills an (R x C) matrix row by row: M = reshape(block, C, R).'
%       2) Reads out column by column: M(:).'
%   Originally adjacent elements (within the same row) end up R positions apart
%   in the interleaved output stream.
%
%   Inputs:
%       v - Row vector whose length is a positive multiple of R * C
%       R - Number of rows in the interleaver matrix (positive integer)
%       C - Number of columns in the interleaver matrix (positive integer)
%   Output:
%       y - Interleaved row vector of the same size as v

if ~isrow(v) || isempty(v)
    error('Input v must be a non-empty row vector');
end

if ~isscalar(R) || ~isscalar(C) || R <= 0 || C <= 0 || mod(R, 1) ~= 0 || mod(C, 1) ~= 0
    error('Dimensions R and C must be positive integers');
end

B = R * C;
if mod(length(v), B) ~= 0
    error('Length of v (%d) must be a multiple of R * C (%d)', length(v), B);
end

numBlocks = length(v) / B;
blocks = reshape(v, B, numBlocks);
outBlocks = zeros(B, numBlocks, 'like', v);

for b = 1:numBlocks
    M = reshape(blocks(:, b), C, R).';   % Fill R x C matrix row-by-row
    outBlocks(:, b) = M(:);               % Read column-by-column
end

y = outBlocks(:).';
end