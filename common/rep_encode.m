function codedBits = rep_encode(dataBits, layout, scheme)
% REP_ENCODE Rate-1/5 repetition encoder with OFDM block zero-padding.
%   codedBits = rep_encode(dataBits, layout, scheme)
%
%   Supported block sizes (per OFDM symbol):
%       * 'bpsk':  51 data bits  -> 255 coded bits + 1 zero pad  = 256 bits
%       * 'qam16': 204 data bits -> 1020 coded bits + 4 zero pads = 1024 bits
%
%   Design decision (layout):
%       'blockwise' (default) repeats the entire 51-bit (or 204-bit) data block
%       5 times [B, B, B, B, B] per OFDM symbol before interleaving, avoiding
%       row-wrap boundaries in the R x C interleaver and maximizing minimum
%       subcarrier separation across all 5 copies. 'bitwise' [b1..b1, b2..b2, ...]
%       is also supported for comparison.
%
%   Inputs:
%       dataBits - Row vector of binary data bits
%       layout   - 'blockwise' (default) or 'bitwise'
%       scheme   - Optional 'bpsk' or 'qam16' (inferred if omitted; required
%                  when length(dataBits) is a multiple of 204)
%   Output:
%       codedBits - Padded binary row vector (256 or 1024 bits per OFDM block)

if nargin < 2 || isempty(layout)
    layout = 'blockwise';
end

if ~isrow(dataBits) || isempty(dataBits) || any(dataBits ~= 0 & dataBits ~= 1)
    error('dataBits must be a non-empty binary row vector');
end

if nargin >= 3 && ~isempty(scheme)
    switch lower(char(scheme))
        case 'bpsk'
            nData = 51;  nPad = 1;
        case 'qam16'
            nData = 204; nPad = 4;
        otherwise
            error('Unsupported scheme for rep_encode: %s', char(scheme));
    end
else
    if mod(length(dataBits), 204) == 0
        nData = 204; nPad = 4;
    elseif mod(length(dataBits), 51) == 0
        nData = 51;  nPad = 1;
    else
        error('Length of dataBits (%d) must be a multiple of 51 or 204', length(dataBits));
    end
end

if mod(length(dataBits), nData) ~= 0
    error('Length of dataBits (%d) is not a multiple of %d', length(dataBits), nData);
end

numBlocks = length(dataBits) / nData;
dataMat = reshape(dataBits, nData, numBlocks);
outLen = nData * 5 + nPad;
outMat = zeros(outLen, numBlocks);

switch lower(char(layout))
    case 'blockwise'
        for b = 1:numBlocks
            blk = dataMat(:, b).';
            outMat(:, b) = [repmat(blk, 1, 5), zeros(1, nPad)].';
        end
    case 'bitwise'
        for b = 1:numBlocks
            blk = dataMat(:, b).';
            outMat(:, b) = [repelem(blk, 1, 5), zeros(1, nPad)].';
        end
    otherwise
        error('Unknown repetition layout: %s (use ''blockwise'' or ''bitwise'')', char(layout));
end

codedBits = outMat(:).';
end