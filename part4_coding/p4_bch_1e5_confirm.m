clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
rng(1);

% =========================================================================
% Predictions Before Running (F5 Confirmation Points near BER = 1e-5):
%
% 1) QPSK + BCH(255,131) at Eb/N0 = 5.5 dB:
%    - Theory Pw = 1.326e-4, Theory BER = 1.013e-5.
%    - Collecting 100 failed codewords requires ~100 / 1.326e-4 ≈ 7.54e5
%      codewords (so maxWords = 1.0e6 collects ~100 word errors in ~5-7 min),
%      confirming the 4.09 dB coding gain (5.50 dB vs. 9.59 dB uncoded).
%
% 2) 16-QAM + BCH(255,131) at Eb/N0 = 9.0 dB:
%    - At 9.0 dB, raw 3-term 16-QAM coded BER is p = 2.665e-2, giving
%      theory Pw = 7.11e-5 and theory BER = 5.41e-6 (bracketing BER = 1e-5
%      at 8.88 dB alongside the 8.5 dB point at 6.25e-5).
% =========================================================================

EbInfo = 1;
Ebc = (131 / 255) * EbInfo;
wordsPerBatch = 4000;   % Multiple of 4 (4000 * 255 = 1,020,000 coded bits)

configs = {
    'qpsk',  5.5, 1.0e6;
    'qam16', 9.0, 1.5e6
};

for k = 1:2
    scheme   = configs{k, 1};
    EbNo_dB  = configs{k, 2};
    maxWords = configs{k, 3};
    
    gc = (131 / 255) * 10^(EbNo_dB / 10);
    if strcmp(scheme, 'qpsk')
        p_raw = q_func(sqrt(2 * gc));
    else
        u = sqrt(0.8 * gc);
        p_raw = 0.75 * q_func(u) + 0.50 * q_func(3 * u) - 0.25 * q_func(5 * u);
    end
    [ber_th, pw_th] = bch_ber_theory(p_raw, 255, 18);
    
    tStart = tic;
    nWordErr = 0;
    nBitErr  = 0;
    nWordsTot = 0;
    
    while nWordErr < 100 && nWordsTot < maxWords
        M_tx = randi([0 1], wordsPerBatch, 131);
        C_tx = bch255131_codec('encode', M_tx);
        
        tx = map_bits(reshape(C_tx.', 1, []), scheme, Ebc);
        rx = add_awgn(tx, EbInfo, EbNo_dB);
        R_rx = reshape(demap_symbols(rx, scheme, Ebc), 255, []).';
        
        [M_rx, ~] = bch255131_codec('decode', R_rx);
        errMat = (M_tx ~= M_rx);
        nWordErr  = nWordErr + sum(any(errMat, 2));
        nBitErr   = nBitErr + sum(errMat(:));
        nWordsTot = nWordsTot + wordsPerBatch;
    end
    elapsed = toc(tStart);
    
    ber_sim = nBitErr / (nWordsTot * 131);
    pw_sim  = nWordErr / nWordsTot;
    
    fprintf('%s + BCH @ %.1f dB (%.1f s): WordErr = %d / %d (Pw = %.4e vs %.4e Th) | Sim BER = %.4e vs %.4e Th (Ratio = %.4f)\n', ...
            upper(scheme), EbNo_dB, elapsed, nWordErr, nWordsTot, pw_sim, pw_th, ber_sim, ber_th, ber_sim / ber_th);
    
    confirm_res.(scheme) = struct('snr', EbNo_dB, 'nWordErr', nWordErr, 'nWords', nWordsTot, ...
                                  'ber_sim', ber_sim, 'ber_th', ber_th, 'pw_sim', pw_sim, 'pw_th', pw_th);
    save('bch_1e5_confirm.mat', 'confirm_res');
end