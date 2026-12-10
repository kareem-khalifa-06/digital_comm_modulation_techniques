clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
rng(1);

% =========================================================================
% Eb Accounting for Rate-1/5 Repetition Coding (EbInfo vs. Ebc):
%   - Let EbInfo = 1 be the energy per INFORMATION bit (the x-axis of all plots).
%   - Because each information bit is repeated 5 times (code rate R_c = 1/5),
%     the energy per CODED bit is Ebc = EbInfo / 5 (-6.99 dB per copy).
%   - Exact calls across the chain:
%       1) map_bits(bits, scheme, Ebc): maps coded bits with energy Ebc = EbInfo / 5.
%       2) add_awgn(x, EbInfo, EbN0_dB) or ofdm_freq_channel(X, EbInfo, EbN0_dB):
%          MUST pass EbInfo (NOT Ebc!) so that N0 = EbInfo / gamma. Passing Ebc
%          would set N0 = EbInfo / (5*gamma) and falsely shift every coded curve
%          6.99 dB to the left.
%       3) demap_symbols(z, scheme, Ebc): pass Ebc = EbInfo / 5 so 16-QAM
%          thresholds scale to the coded symbol energy Esc = 4 * Ebc.
%   - AWGN sanity check: In AWGN, summing 5 soft BPSK copies of energy Ebc = EbInfo/5
%     gives combined SNR = 5 * (Ebc / N0) = EbInfo / N0 = gamma, landing
%     identically on the uncoded BPSK curve (zero coding gain in AWGN).
% =========================================================================

% =========================================================================
% Why MRC Soft Combining (sum(Re(conj(H).*Y)) = sum(|H|^2 * z)) Beats Plain
% Summing of Equalized Values z = Y ./ H Under Fading:
%   After zero-forcing equalization z_i = Y_i / H_i = x + n_i / H_i, the noise
%   variance on copy i is N0 / |H_i|^2. Plain unweighted summing sum(z_i) gives
%   deeply faded copies (|H_i| << 1) equal weight to strong copies, letting
%   huge noise spikes n_i / H_i swamp the decision. Weighting each z_i by its
%   instantaneous channel power |H_i|^2 yields:
%       sum_i |H_i|^2 * z_i = sum_i |H_i|^2 * (Y_i / H_i) = sum_i conj(H_i) * Y_i
%   whose real part is exact Maximal-Ratio Combining (MRC), maximizing post-
%   combining SNR = sum_i |H_i|^2 * (Ebc / N0).
% =========================================================================

% =========================================================================
% Predictions Before Running:
% 1) Noiseless round trip (rep_encode -> interleave -> deinterleave -> rep_decode)
%    for both layouts ('blockwise', 'bitwise') and both schemes ('bpsk', 'qam16'):
%    0 hard errors, 0 soft errors, and exact output lengths (51*10 = 510 for
%    BPSK, 204*10 = 2040 for 16-QAM).
% 2) Hand-crafted error-injection test on hard majority decoding:
%    - Flipping 2 of the 5 copies of every data bit: BER = 0.0000 (d_min = 5
%      corrects floor((5-1)/2) = 2 errors per codeword).
%    - Flipping 3 of the 5 copies of every data bit: BER = 1.0000 (3 flipped
%      bits form the majority and invert every decoded bit).
% =========================================================================

% -------------------------------------------------------------------------
% Step 1 & 2: Noiseless Round-Trip Verification (Both Layouts & Both Schemes)
% -------------------------------------------------------------------------
M_test = 10;
configs = {
    'bpsk',  51,  16, 16;
    'qam16', 204, 32, 32
};
layouts = {'blockwise', 'bitwise'};

fprintf('=== Step 2: Noiseless Repetition + Interleaver Round-Trip Checks ===\n');
for c = 1:size(configs, 1)
    scheme = configs{c, 1};
    nData  = configs{c, 2};
    R      = configs{c, 3};
    C      = configs{c, 4};
    
    dataIn = randi([0 1], 1, nData * M_test);
    
    for l = 1:length(layouts)
        layout = layouts{l};
        
        coded = rep_encode(dataIn, layout, scheme);
        interl = interleave(coded, R, C);
        deinterl = deinterleave(interl, R, C);
        
        dataHard = rep_decode(deinterl, 'hard', layout, scheme);
        softMetrics = 2 * deinterl - 1;
        dataSoft = rep_decode(softMetrics, 'soft', layout, scheme);
        
        [eHard, ~] = count_errors(dataIn, dataHard);
        [eSoft, ~] = count_errors(dataIn, dataSoft);
        
        fprintf('  %-5s | %-9s | Len in/coded/out = %4d / %5d / %4d | Hard Err = %d | Soft Err = %d\n', ...
                upper(scheme), layout, length(dataIn), length(coded), length(dataHard), eHard, eSoft);
    end
end
fprintf('\n');

% -------------------------------------------------------------------------
% Step 3: Error-Correction Check by Hand (2 Flips vs. 3 Flips per Codeword)
% -------------------------------------------------------------------------
fprintf('=== Step 3: Hand Error-Injection Check (Hard Majority Vote) ===\n');
for c = 1:size(configs, 1)
    scheme = configs{c, 1};
    nData  = configs{c, 2};
    
    dataIn = randi([0 1], 1, nData);
    coded = rep_encode(dataIn, 'blockwise', scheme);
    
    % Flip 2 of the 5 copies (copies 1 and 4) for every single data bit
    coded_2flip = coded;
    flipIdx2 = [1:nData, (3*nData + 1):(4*nData)];
    coded_2flip(flipIdx2) = 1 - coded_2flip(flipIdx2);
    dec_2flip = rep_decode(coded_2flip, 'hard', 'blockwise', scheme);
    [~, ber_2flip] = count_errors(dataIn, dec_2flip);
    
    % Flip 3 of the 5 copies (copies 1, 3, and 5) for every single data bit
    coded_3flip = coded;
    flipIdx3 = [1:nData, (2*nData + 1):(3*nData), (4*nData + 1):(5*nData)];
    coded_3flip(flipIdx3) = 1 - coded_3flip(flipIdx3);
    dec_3flip = rep_decode(coded_3flip, 'hard', 'blockwise', scheme);
    [~, ber_3flip] = count_errors(dataIn, dec_3flip);
    
    fprintf('  %-5s (nData = %3d): 2 flips -> BER = %.4f (Pred: 0.0000) | 3 flips -> BER = %.4f (Pred: 1.0000)\n', ...
            upper(scheme), nData, ber_2flip, ber_3flip);
end
fprintf('\n');

% -------------------------------------------------------------------------
% Step 4: Subcarrier Separation Statistics
% -------------------------------------------------------------------------
fprintf('=== Step 4: Subcarrier Separation Across 5 Copies ===\n');
for c = 1:size(configs, 1)
    scheme = configs{c, 1};
    nData  = configs{c, 2};
    R      = configs{c, 3};
    C      = configs{c, 4};
    bitsPerSub = bits_per_symbol(scheme);
    nPad = R * C - 5 * nData;
    
    for l = 1:length(layouts)
        layout = layouts{l};
        if strcmp(layout, 'bitwise')
            tagged = [repelem(1:nData, 1, 5), zeros(1, nPad)];
        else
            tagged = [repmat(1:nData, 1, 5), zeros(1, nPad)];
        end
        interlTagged = interleave(tagged, R, C);
        
        minDists = zeros(1, nData);
        for d = 1:nData
            subPos = ceil(find(interlTagged == d) / bitsPerSub);
            minDists(d) = min(diff(sort(subPos)));
        end
        fprintf('  %-5s | %-9s | Min sub dist = %2d | Frac(dist >= 8) = %5.1f%% | Collisions = %d\n', ...
                upper(scheme), layout, min(minDists), 100 * mean(minDists >= 8), sum(minDists == 0));
    end
end