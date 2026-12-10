clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));

% =========================================================================
% Predictions Before Running (Subcarrier Mapping After Interleaving):
%   For 16-QAM (204 data bits -> 1020 coded bits + 4 pad = 1024 bits, R = 32, C = 32,
%   subcarrier index s = ceil(pos / 4) in 1..256):
%   1) 'bitwise' layout [b1..b1, b2..b2, ...]:
%      - Inside a 32-bit interleaver row, consecutive copies sit 32 bits apart in
%        the interleaved stream, which is 32 / 4 = 8 subcarriers apart.
%      - Whenever a 5-bit group crosses a 32-bit row boundary (every 32 inputs,
%        affecting ~4/32 = 12.5% to 5/32 = 15.6% of data bits), c wraps from 31
%        to 0 and r increments by 1, shifting the output by 1 - 31*32 = -991 bits
%        (-247.75 subcarriers), so copies straddling the wrap land only 1 or 2
%        subcarriers apart!
%      - Predicted minimum pairwise subcarrier distance: 1 (or 2) subcarriers;
%        fraction of bits with all copies >= 8 subcarriers apart: ~85-87%.
%      - Zero collisions (min distance >= 1, so no two copies share the same
%        subcarrier, since 5 consecutive columns map to 5 distinct column blocks).
%   2) 'blockwise' layout [B, B, B, B, B] (copies separated by 204 input bits):
%      - Since 204 = 6*32 + 12, consecutive block copies advance by 6 rows and
%        12 columns in the 32x32 matrix -> output shift = 12*32 + 6 = 390 bits
%        (mod 1024) -> ~97-98 subcarriers apart (mod 256).
%      - Predicted minimum pairwise subcarrier distance: ~30-50 subcarriers
%        (much larger than bitwise's 1-2!), and 100% of bits have copies >= 8
%        subcarriers apart, with zero subcarrier collisions!
%
%   For BPSK (51 data bits -> 255 coded bits + 1 pad = 256 bits, R = 16, C = 16,
%   subcarrier index s = pos in 1..256):
%   1) 'bitwise' layout: non-wrapping groups sit R = 16 subcarriers apart (~75%
%      of bits), while groups straddling a 16-bit row boundary wrap to 1 subcarrier
%      apart (min distance = 1, zero collisions).
%   2) 'blockwise' layout (copies 51 bits apart = 3*16 + 3): output shift is
%      3*16 + 3 = 51 subcarriers apart -> min pairwise subcarrier distance = 51
%      subcarriers (100% of bits >= 16 apart, zero collisions!).
% =========================================================================

configs = {
    'BPSK (51 -> 256)',    51,  1, 16, 16, 1;
    '16-QAM (204 -> 1024)', 204, 4, 32, 32, 4
};

layouts = {'bitwise', 'blockwise'};

for c = 1:size(configs, 1)
    label   = configs{c, 1};
    nData   = configs{c, 2};
    nPad    = configs{c, 3};
    R       = configs{c, 4};
    C       = configs{c, 5};
    bitsPerSub = configs{c, 6};
    
    fprintf('=== %s (R = %d, C = %d, bits/subcarrier = %d) ===\n', ...
            label, R, C, bitsPerSub);
    
    for l = 1:length(layouts)
        layout = layouts{l};
        idxVec = 1:nData;
        
        if strcmp(layout, 'bitwise')
            codedIdx = repelem(idxVec, 1, 5);
        else
            codedIdx = repmat(idxVec, 1, 5);
        end
        paddedIdx = [codedIdx, zeros(1, nPad)];
        
        % Interleave the bit-index tags and map output positions to subcarriers
        interleavedIdx = interleave(paddedIdx, R, C);
        
        minDists = zeros(1, nData);
        for d = 1:nData
            outPos = find(interleavedIdx == d);
            subIdx = ceil(outPos / bitsPerSub);
            % Minimum pairwise subcarrier distance among the 5 copies
            pairDists = pdist(subIdx.');
            minDists(d) = min(pairDists);
        end
        
        fracGe8 = mean(minDists >= 8);
        nCollisions = sum(minDists == 0);
        
        fprintf('  Layout: %-9s | Min sub dist = %2d | Median dist = %2.0f | Frac(dist >= 8) = %5.1f%% | Collisions = %d\n', ...
                layout, min(minDists), median(minDists), 100 * fracGe8, nCollisions);
    end
    fprintf('\n');
end