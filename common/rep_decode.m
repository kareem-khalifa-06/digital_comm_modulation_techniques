function dataBits = rep_decode(rxIn, mode, layout, scheme, H_sub)
% REP_DECODE Rate-1/5 repetition decoder (hard majority or soft/MRC combining).
%   dataBits = rep_decode(rxIn, mode, layout, scheme, H_sub)
%
%   Block sizes (discards trailing pad bits per OFDM symbol):
%       * 'bpsk':  256 coded inputs -> strips 1 pad -> decodes 51 data bits
%       * 'qam16': 1024 coded inputs -> strips 4 pads -> decodes 204 data bits
%
%   Decoding modes:
%       * 'hard': rxIn is a binary 0/1 row vector; takes majority vote (>= 3 of 5).
%       * 'soft': rxIn is a real soft-metric row vector (LLR-like decision values
%                 where positive => bit 1, negative => bit 0).
%                 - If H_sub (optional channel gain per coded bit) is omitted or
%                   empty, sums the 5 equalized soft values directly (optimal in AWGN).
%                 - If H_sub is provided (e.g., |H|^2 weights or raw Y with H),
%                   weights each copy by |H|^2: sum(|H_i|^2 * z_i) = sum(Re(conj(H_i)*Y_i))
%                   for BPSK (Maximal-Ratio Combining, MRC), preventing deeply
%                   faded noisy copies from corrupting the sum.
%
%   Inputs:
%       rxIn   - Row vector of received coded bits ('hard') or soft metrics ('soft')
%       mode   - 'hard' (default) or 'soft'
%       layout - 'blockwise' (default) or 'bitwise'
%       scheme - Optional 'bpsk' or 'qam16' (inferred from 256 vs 1024 if omitted)
%       H_sub  - Optional row vector of complex channel gains matching rxIn
%   Output:
%       dataBits - Decoded binary data bit row vector (51 or 204 bits per block)

if nargin < 2 || isempty(mode)
    mode = 'hard';
end
if nargin < 3 || isempty(layout)
    layout = 'blockwise';
end

if ~isrow(rxIn) || isempty(rxIn)
    error('rxIn must be a non-empty row vector');
end

if nargin >= 4 && ~isempty(scheme)
    switch lower(char(scheme))
        case 'bpsk'
            blkLen = 256;  nData = 51;
        case 'qam16'
            blkLen = 1024; nPad = 4; nData = 204; %#ok<NASGU>
        otherwise
            error('Unsupported scheme: %s', char(scheme));
    end
else
    if mod(length(rxIn), 1024) == 0
        blkLen = 1024; nData = 204;
    elseif mod(length(rxIn), 256) == 0
        blkLen = 256;  nData = 51;
    else
        error('Length of rxIn (%d) must be a multiple of 256 or 1024', length(rxIn));
    end
end

if mod(length(rxIn), blkLen) ~= 0
    error('Length of rxIn (%d) is not a multiple of %d', length(rxIn), blkLen);
end

useWeights = (nargin >= 5 && ~isempty(H_sub));
if useWeights && ~isequal(size(H_sub), size(rxIn))
    error('H_sub must have the exact same size as rxIn');
end

numBlocks = length(rxIn) / blkLen;
rxMat = reshape(rxIn, blkLen, numBlocks);
if useWeights
    hMat = reshape(H_sub, blkLen, numBlocks);
end

outMat = zeros(nData, numBlocks);

for b = 1:numBlocks
    % Discard trailing pad bits (keep first 5 * nData elements)
    payload = rxMat(1 : 5 * nData, b).';
    if useWeights
        wPayload = abs(hMat(1 : 5 * nData, b).').^2;
    else
        wPayload = ones(1, 5 * nData);
    end
    
    % Arrange into a (5 x nData) matrix where each column holds the 5 copies of one bit
    switch lower(char(layout))
        case 'blockwise'
            copies  = reshape(payload, nData, 5).';
            weights = reshape(wPayload, nData, 5).';
        case 'bitwise'
            copies  = reshape(payload, 5, nData);
            weights = reshape(wPayload, 5, nData);
        otherwise
            error('Unknown layout: %s', char(layout));
    end
    
    switch lower(char(mode))
        case 'hard'
            % Majority vote: >= 3 ones out of 5 -> 1, else 0
            outMat(:, b) = double(sum(copies, 1) >= 3).';
        case 'soft'
            % MRC-weighted soft sum (weights = |H|^2 when H_sub given, else 1)
            metric = sum(weights .* copies, 1);
            outMat(:, b) = double(metric >= 0).';
        otherwise
            error('Unknown decode mode: %s (use ''hard'' or ''soft'')', char(mode));
    end
end

dataBits = outMat(:).';
end