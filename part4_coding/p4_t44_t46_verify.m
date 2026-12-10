clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));

% -------------------------------------------------------------------------
% 1) Hamming(15,11) @ 9.0 dB up to 400 word errors (< 15 s)
% -------------------------------------------------------------------------
rng(42);
EbInfo = 1;
Ebc_h = (11 / 15) * EbInfo;
Nb_msgs = 4e5;   % 4.4e6 message bits per batch
nWordErr = 0; nBitErr = 0; nBitsTot = 0;

t0 = tic;
while nWordErr < 400 && nBitsTot < 4e8
    M_tx = randi([0 1], Nb_msgs, 11);
    C_tx = hamming1511_encode(M_tx);
    rx = add_awgn(bpsk_mapper(reshape(C_tx.', 1, []), Ebc_h), EbInfo, 9.0);
    M_rx = hamming1511_decode(reshape(bpsk_demapper(rx), 15, []).');
    errMat = (M_tx ~= M_rx);
    nWordErr = nWordErr + sum(any(errMat, 2));
    nBitErr  = nBitErr + sum(errMat(:));
    nBitsTot = nBitsTot + 11 * Nb_msgs;
end
ber_h9 = nBitErr / nBitsTot;
th_h9  = hamming_ber_theory(9.0, 15, 11, @hamming1511_decode);
fprintf('Hamming(15,11) @ 9.0 dB (%.1f s): nWordErr=%d, nBitErr=%d, nBitsTot=%d, bits/wordErr=%.3f | Sim BER=%.4e vs Th=%.4e (Ratio=%.4f)\n\n', ...
        toc(t0), nWordErr, nBitErr, nBitsTot, nBitErr/nWordErr, ber_h9, th_h9, ber_h9/th_h9);

% -------------------------------------------------------------------------
% 2) 16-QAM + BCH(255,131) @ 8.5 dB (400 word errs) & @ 9.0 dB (fresh seed)
% -------------------------------------------------------------------------
Ebc_b = (131 / 255) * EbInfo;
wordsPerBatch = 4000;

runs = {
    8.5, 400, 1.0e6, 101;
    9.0, 100, 2.5e6, 202
};

for r = 1:2
    EbNo_dB  = runs{r, 1};
    targW    = runs{r, 2};
    maxWords = runs{r, 3};
    seedVal  = runs{r, 4};
    
    rng(seedVal);
    gc = (131 / 255) * 10^(EbNo_dB / 10);
    u = sqrt(0.8 * gc);
    p_raw = 0.75 * q_func(u) + 0.50 * q_func(3 * u) - 0.25 * q_func(5 * u);
    [ber_th, pw_th] = bch_ber_theory(p_raw, 255, 18);
    
    t1 = tic;
    wErr = 0; bErr = 0; wTot = 0;
    while wErr < targW && wTot < maxWords
        M_tx = randi([0 1], wordsPerBatch, 131);
        C_tx = bch255131_codec('encode', M_tx);
        tx = map_bits(reshape(C_tx.', 1, []), 'qam16', Ebc_b);
        rx = add_awgn(tx, EbInfo, EbNo_dB);
        R_rx = reshape(demap_symbols(rx, 'qam16', Ebc_b), 255, []).';
        [M_rx, ~] = bch255131_codec('decode', R_rx);
        errMat = (M_tx ~= M_rx);
        wErr = wErr + sum(any(errMat, 2));
        bErr = bErr + sum(errMat(:));
        wTot = wTot + wordsPerBatch;
    end
    ber_sim = bErr / (wTot * 131);
    fprintf('QAM16 + BCH @ %.1f dB (seed %d, %.1f s): WordErr=%d / %d | Sim BER=%.4e vs Th=%.4e (Ratio=%.4f)\n', ...
            EbNo_dB, seedVal, toc(t1), wErr, wTot, ber_sim, ber_th, ber_sim/ber_th);
    
    if EbNo_dB == 9.0
        % Pool with Run 1 (92 word errors, 937 bit errors in 2,000,000 words)
        wPool = 92 + wErr;
        bPool = round(3.5763e-6 * 2e6 * 131) + bErr;
        wTotPool = 2e6 + wTot;
        berPool = bPool / (wTotPool * 131);
        fprintf('  --> Pooled 9.0 dB (Run 1 + Run 2): WordErr=%d / %d | Pooled BER=%.4e vs Th=%.4e (Ratio=%.4f)\n', ...
                wPool, wTotPool, berPool, ber_th, berPool/ber_th);
    end
end