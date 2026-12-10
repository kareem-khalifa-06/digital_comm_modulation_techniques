clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
rng(1);

% =========================================================================
% Predictions Before Running (BCH(255,131,t=18) Basics & Gates):
%
% 1) Codec choice: Communications Toolbox (bchenc/bchdec) is not installed in
%    this MATLAB Online environment, so we use our base-MATLAB GF(2^8)
%    Berlekamp-Massey + Chien search codec (common/bch255131_codec.m) with
%    n = 255, k = 131, and t = 18 (designed distance d_min >= 2t + 1 = 37).
%
% 2) Gate 1 (Noiseless round trip) & Gate 2 (Exactly t = 18 errors/word):
%    - Gate 1: 0 bit errors and cnumerr = 0 on every codeword.
%    - Gate 2: 0 bit errors and cnumerr = 18 on every codeword.
%
% 3) Gate 3 (t + 1 = 19 random errors in every codeword):
%    - Because a bounded-distance decoder only searches spheres of radius
%      t = 18 around valid codewords (and the volume fraction of radius-18
%      spheres in {0,1}^255 is tiny, ~1/18! ≈ 1.5e-16), virtually 100% of
%      19-error patterns fall outside all decoding spheres and report
%      cnumerr = -1 (decoder failure, returning the un-corrected systematic
%      received word R(:, 1:131)).
%
% 4) Gate 4 (Raw coded-bit BER at Eb/N0 = 4 dB):
%    - Rate R = 131/255 = 0.5137 -> Ebc = (131/255)*Eb (-2.89 dB).
%    - At Eb/N0 = 4 dB (gamma = 2.5119), coded SNR is gamma_c = 1.2904,
%      giving raw coded BER p = Q(sqrt(2 * 1.2904)) = 5.41e-2 (matching
%      within 1-2%).
% =========================================================================

% -------------------------------------------------------------------------
% Verify bch_ber_theory Pw against 1 - sum_{j=0}^t C(n,j) p^j (1-p)^(n-j)
% -------------------------------------------------------------------------
p_test = 0.05;
[ber_t, pw_t] = bch_ber_theory(p_test, 255, 18);
j_all = 0:18;
log_b_low = gammaln(256) - gammaln(j_all + 1) - gammaln(256 - j_all);
pw_ref = 1 - sum(exp(log_b_low + j_all*log(p_test) + (255 - j_all)*log1p(-p_test)));
assert(abs(pw_t - pw_ref) < 1e-12, 'bch_ber_theory Pw check failed!');
fprintf('bch_ber_theory Pw identity check at p = 0.05: diff = %.4e (OK)\n\n', abs(pw_t - pw_ref));

% -------------------------------------------------------------------------
% Gate 1: Noiseless Round Trip (500 Codewords)
% -------------------------------------------------------------------------
M_clean = randi([0 1], 500, 131);
C_clean = bch255131_codec('encode', M_clean);
[M_rec1, cerr1] = bch255131_codec('decode', C_clean);
assert(isequal(M_rec1, M_clean) && all(cerr1 == 0), 'Gate 1 failed!');
fprintf('Gate 1 (Noiseless 500 words): 0 message errors, all cnumerr == 0 (OK)\n');

% -------------------------------------------------------------------------
% Gate 2: Exactly t = 18 Random Bit Flips in Every Word (500 Codewords)
% -------------------------------------------------------------------------
R_18 = C_clean;
for r = 1:500
    flips = randperm(255, 18);
    R_18(r, flips) = 1 - R_18(r, flips);
end
[M_rec2, cerr2] = bch255131_codec('decode', R_18);
assert(isequal(M_rec2, M_clean) && all(cerr2 == 18), 'Gate 2 failed!');
fprintf('Gate 2 (t = 18 errors/word):  0 message errors, all cnumerr == 18 (OK)\n');

% -------------------------------------------------------------------------
% Gate 3: t + 1 = 19 Random Bit Flips in Every Word (500 Codewords)
% -------------------------------------------------------------------------
R_19 = C_clean;
for r = 1:500
    flips = randperm(255, 19);
    R_19(r, flips) = 1 - R_19(r, flips);
end
[~, cerr3] = bch255131_codec('decode', R_19);
nFail19 = sum(cerr3 == -1);
fprintf('Gate 3 (t+1 = 19 errors/word): %d / 500 flagged as failure (cnumerr == -1)\n', nFail19);

% -------------------------------------------------------------------------
% Gate 4: Raw Coded-Bit BER Check at Eb/N0 = 4 dB (EbInfo vs Ebc)
% -------------------------------------------------------------------------
EbInfo = 1;
Ebc = (131 / 255) * EbInfo;
M_g4 = randi([0 1], 2000, 131);
C_g4 = bch255131_codec('encode', M_g4);
tx_g4 = bpsk_mapper(reshape(C_g4.', 1, []), Ebc);
rx_g4 = add_awgn(tx_g4, EbInfo, 4);
rxBits_g4 = bpsk_demapper(rx_g4);

raw_ber_sim = mean(reshape(C_g4.', 1, []) ~= rxBits_g4);
raw_ber_th  = q_func(sqrt(2 * (131 / 255) * 10^(4 / 10)));
fprintf('Gate 4 (Raw coded BER @ 4 dB): Sim = %.4e | Theory = %.4e (Ratio = %.4f)\n\n', ...
        raw_ber_sim, raw_ber_th, raw_ber_sim / raw_ber_th);

% -------------------------------------------------------------------------
% Speed Benchmark: Encode + Decode 2,000 Noisy Codewords at Eb/N0 = 3 dB
% -------------------------------------------------------------------------
tic;
M_bm = randi([0 1], 2000, 131);
C_bm = bch255131_codec('encode', M_bm);
rx_bm = add_awgn(bpsk_mapper(reshape(C_bm.', 1, []), Ebc), EbInfo, 3);
R_bm = reshape(bpsk_demapper(rx_bm), 255, []).';
[M_dec_bm, cerr_bm] = bch255131_codec('decode', R_bm);
t_2000 = toc;
fprintf('Speed Benchmark (2,000 noisy words @ 3 dB): %.3f s (Word errors = %d)\n\n', ...
        t_2000, sum(any(M_bm ~= M_dec_bm, 2)));

% -------------------------------------------------------------------------
% Theory Sweep Table to Select Sweep Range & Compute Predictions
% -------------------------------------------------------------------------
snrDesign = 1.5:0.5:5.5;
p_design = q_func(sqrt(2 * (131 / 255) * 10.^(snrDesign / 10)));
[ber_design, pw_design] = bch_ber_theory(p_design, 255, 18);
unc_design = q_func(sqrt(2 * 10.^(snrDesign / 10)));

fprintf('=== BCH(255,131) Theory Table for Sweep Design ===\n');
fprintf('Eb/N0 | Raw p      | Word Err Pw | Decoded BER | Uncoded BPSK\n');
fprintf('--------------------------------------------------------------\n');
for k = 1:length(snrDesign)
    fprintf(' %4.1f | %.4e | %.4e  | %.4e  | %.4e\n', ...
            snrDesign(k), p_design(k), pw_design(k), ber_design(k), unc_design(k));
end

snr_pw1e2   = fzero(@(s) nth_out(@() bch_ber_theory(q_func(sqrt(2*(131/255)*10^(s/10))), 255, 18), 2) - 1e-2, 3.5);
snr_ber1e5  = fzero(@(s) bch_ber_theory(q_func(sqrt(2*(131/255)*10^(s/10))), 255, 18) - 1e-5, 4.3);
snr_unc1e5  = fzero(@(s) q_func(sqrt(2 * 10^(s/10))) - 1e-5, 9.6);
fprintf('\nTheory Milestones:\n');
fprintf('  Eb/N0 where Pw = 1e-2         : %.2f dB\n', snr_pw1e2);
fprintf('  Eb/N0 where BCH BER = 1e-5    : %.2f dB (Uncoded = %.2f dB -> Gain = %.2f dB)\n', ...
        snr_ber1e5, snr_unc1e5, snr_unc1e5 - snr_ber1e5);

function out = nth_out(fn, idx)
tmp = cell(1, idx);
[tmp{:}] = fn();
out = tmp{idx};
end