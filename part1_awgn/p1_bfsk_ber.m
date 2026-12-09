clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'common'));
rng(1);
tic

% =========================================================================
% 1) Paper Derivation of Coherent BFSK BER Theory:
%    Let the received correlator outputs be z1 = real(y) and z2 = imag(y).
%    Given bit 0 is transmitted at (sqrt(Eb), 0):
%      z1 = sqrt(Eb) + n1,   where n1 ~ N(0, N0/2)
%      z2 = 0        + n2,   where n2 ~ N(0, N0/2), independent of n1.
%    Define the decision statistic d = z1 - z2 = sqrt(Eb) + (n1 - n2):
%      - Mean:     E[d | bit 0]   = sqrt(Eb)
%      - Variance: Var(d | bit 0) = Var(n1) + Var(n2) = N0/2 + N0/2 = N0
%      - Std dev:  sigma_d        = sqrt(N0)
%    An error occurs when d < 0:
%      Pb = P(d < 0 | bit 0) = Q( E[d] / sigma_d ) = Q( sqrt(Eb / N0) ).
% =========================================================================

% =========================================================================
% 2) Predictions Before Running (N_batch = 1.2e6, maxBits = 3e7, 0:1:12 dB):
%    - Horizontal dB gap to BPSK at BER = 1e-3:
%      BPSK has Pb = Q(sqrt(2*Eb/N0)) while coherent BFSK has Pb = Q(sqrt(Eb/N0)).
%      Matching arguments requires (Eb/N0)_BFSK = 2 * (Eb/N0)_BPSK, so BFSK sits
%      10*log10(2) = +3.0103 dB (exactly 3.01 dB) to the right of BPSK at ALL BERs
%      (at BER = 1e-3: ~9.80 dB for BFSK vs. ~6.79 dB for BPSK).
%    - Expected error count at 12 dB for one batch of 1.2e6 bits:
%      At 12 dB: Eb/N0 = 10^(12/10) ≈ 15.8489 -> sqrt(Eb/N0) ≈ 3.9811
%      Pb(12 dB) = Q(3.9811) ≈ 3.43e-5
%      In one batch of 1.2e6 bits: nErr ≈ 1.2e6 * 3.43e-5 ≈ 41.2 errors (~41 errors).
%    - Implied batch count at 12 dB to reach >= 100 errors:
%      ceil(100 / 41.2) = 3 batches (3.6e6 bits total, yielding ~124 errors).
% =========================================================================

Eb = 1;
N_test = 1e6;

% Noiseless round-trip check
testBits = randi([0 1], 1, N_test);
testSyms = bfsk_mapper(testBits, Eb);
[nErr0, ber0] = count_errors(testBits, bfsk_demapper(testSyms));
fprintf('Noiseless check -> mean(|x|^2) = %.4f (expected Eb = %.1f) | nErr = %d | BER = %.4e\n\n', ...
        mean(abs(testSyms).^2), Eb, nErr0, ber0);

% Batch BER sweep over 0:1:12 dB
Nb = 1.2e6;
maxBits = 3e7;
EbNo_dB_vec = 0:1:12;
numPts = length(EbNo_dB_vec);

ber_bfsk_sim = zeros(1, numPts);
nErr_vec = zeros(1, numPts);
nBits_vec = zeros(1, numPts);

fprintf('Eb/N0 (dB) |  nErrTot  |  nBitsTot  |  BFSK Sim BER  | BFSK Theory\n');
fprintf('--------------------------------------------------------------------\n');

for k = 1:numPts
    EbNo_dB = EbNo_dB_vec(k);
    EbNo_lin = 10^(EbNo_dB / 10);
    
    nErrTot = 0;
    nBitsTot = 0;
    
    while nErrTot < 100 && nBitsTot < maxBits
        bits = randi([0 1], 1, Nb);
        x = bfsk_mapper(bits, Eb);
        y = add_awgn(x, Eb, EbNo_dB);
        rxBits = bfsk_demapper(y);
        
        [e, ~] = count_errors(bits, rxBits);
        nErrTot = nErrTot + e;
        nBitsTot = nBitsTot + Nb;
    end
    
    nErr_vec(k) = nErrTot;
    nBits_vec(k) = nBitsTot;
    ber_bfsk_sim(k) = nErrTot / nBitsTot;
    ber_th_pt = q_func(sqrt(EbNo_lin));
    
    fprintf('   %4.1f    | %9d | %10d |   %.4e   |  %.4e\n', ...
            EbNo_dB, nErrTot, nBitsTot, ber_bfsk_sim(k), ber_th_pt);
end

ber_bfsk_sim(ber_bfsk_sim == 0) = NaN;

% Smooth theoretical curves on finer axis
EbNo_dB_fine = 0:0.1:12;
EbNo_lin_fine = 10.^(EbNo_dB_fine / 10);
ber_bfsk_theory = q_func(sqrt(EbNo_lin_fine));
ber_bpsk_theory = q_func(sqrt(2 * EbNo_lin_fine));

figure(1);
semilogy(EbNo_dB_vec, ber_bfsk_sim, 'o', 'LineWidth', 1.5, 'MarkerSize', 7);
hold on;
semilogy(EbNo_dB_fine, ber_bfsk_theory, '-', 'LineWidth', 1.5);
semilogy(EbNo_dB_fine, ber_bpsk_theory, '--', 'LineWidth', 1.5);
grid on;
ylim([1e-6 1]);
xlim([0 12]);
xlabel('E_b/N_0 (dB)');
ylabel('Bit Error Rate (BER)');
title('Coherent Orthogonal BFSK vs. BPSK Bit Error Rate in AWGN');
legend('Coherent BFSK (Sim)', 'Coherent BFSK Theory: Q(\surd(E_b/N_0))', ...
       'BPSK Theory: Q(\surd(2E_b/N_0))', 'Location', 'southwest');

% =========================================================================
% Waveform-Level Cross-Check at Eb/N0 = 6 dB (N_wav = 2e4 bits):
%   Prediction after fixing sigma_w = sqrt(N0_wav / dt):
%     - Because baseband energy is E_base = 2*Eb, each real/imag component of
%       complex baseband AWGN needs variance N0_wav / dt (so total complex sample
%       variance is 2*N0_wav / dt), giving correlator output variance:
%         Var(z1) = (1/4) * E_base * (N0_wav / dt) * dt = Eb * N0_wav / 2.
%     - Expected BER at 6 dB: Q(sqrt(10^(6/10))) = Q(1.9953) ≈ 2.30e-2
%       (roughly 460 errors out of 20,000 bits).
% =========================================================================
N_wav = 2e4;
Ns = 64;              % Samples per bit period
Tb = 1;
dt = Tb / Ns;
t = (0:Ns-1) * dt;
df = 0.5 / Tb;        % Minimum orthogonal coherent spacing

s1_tilde = sqrt(2 * Eb / Tb) * exp(-1j * pi * df * t);
s2_tilde = sqrt(2 * Eb / Tb) * exp(+1j * pi * df * t);

bits_wav = randi([0 1], 1, N_wav);
EbNo_wav_dB = 6;
N0_wav = Eb / 10^(EbNo_wav_dB / 10);

% Baseband equivalent complex noise: each component has variance N0_wav / dt
sigma_w = sqrt(N0_wav / dt);

% Direct noise variance verification on z1 (4,000 noise-only realizations)
N_noise_chk = 4000;
z1_noise = zeros(1, N_noise_chk);
for idx = 1:N_noise_chk
    w_only = sigma_w * (randn(1, Ns) + 1j * randn(1, Ns));
    z1_noise(idx) = 0.5 * real(sum(w_only .* conj(s1_tilde)) * dt);
end
fprintf('\nDirect correlator noise check @ 6 dB: measured var(z1) = %.4f | expected Eb*N0/2 = %.4f\n', ...
        var(z1_noise), Eb * N0_wav / 2);

% Full waveform BER run
nErr_wav = 0;
for bIdx = 1:N_wav
    if bits_wav(bIdx) == 0
        s_tx = s1_tilde;
    else
        s_tx = s2_tilde;
    end
    w = sigma_w * (randn(1, Ns) + 1j * randn(1, Ns));
    r = s_tx + w;
    
    % Coherent matched-filter correlators: z_i = (1/2)*Re{ <r, s_i_tilde> }
    z1 = 0.5 * real(sum(r .* conj(s1_tilde)) * dt);
    z2 = 0.5 * real(sum(r .* conj(s2_tilde)) * dt);
    
    b_hat = double(z1 < z2);
    if b_hat ~= bits_wav(bIdx)
        nErr_wav = nErr_wav + 1;
    end
end

ber_wav = nErr_wav / N_wav;
fprintf('Waveform cross-check @ 6 dB (N = %d): nErr = %d | BER_wav = %.4e (Theory = %.4e)\n', ...
        N_wav, nErr_wav, ber_wav, q_func(sqrt(10^(6/10))));

toc

% =========================================================================
% Written Answer: Why Coherent BFSK Needs 3 dB More Eb/N0 Than BPSK
%   For the same energy per bit Eb, antipodal BPSK places its two signal
%   points at -sqrt(Eb) and +sqrt(Eb) (180 degrees apart), giving a Euclidean
%   distance of d_BPSK = 2*sqrt(Eb), whereas orthogonal BFSK places its two
%   signal points at (sqrt(Eb), 0) and (0, sqrt(Eb)) (90 degrees apart), giving
%   a Euclidean distance of d_BFSK = sqrt(Eb + Eb) = sqrt(2*Eb). Because
%   d_BFSK^2 = 2*Eb is half of d_BPSK^2 = 4*Eb, coherent BFSK requires twice the
%   Eb/N0 (+3.01 dB) to achieve the identical error probability Q(d / (2*sigma)).
% =========================================================================