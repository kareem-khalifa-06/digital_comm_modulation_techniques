clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
rng(1);
tic

% =========================================================================
% Derivations Summary (Rayleigh Flat Fading):
% 1) BPSK & QPSK Exact Closed Form:
%      Pb(gamma) = 0.5 * (1 - sqrt(gamma / (1 + gamma)))  ≈  1 / (4*gamma)
% 2) 16-QAM Approximation (substituting gamma' = 0.4*gamma into T2.3 integral):
%      Pb_16QAM(gamma) ≈ (3/8) * (1 - sqrt(0.4*gamma / (1 + 0.4*gamma)))
%                      ≈ (3/4) / (4 * 0.4 * gamma) = 15 / (32 * gamma) ≈ 0.46875 / gamma
% =========================================================================

% =========================================================================
% Predictions Before Running (Eb = 1, Nb = 1.2e6, maxBits = 3e7, 0:2:30 dB):
%
% 1) QPSK vs. BPSK BER relationship:
%    Identical exact BER curve across all SNRs. Conditioned on x = |h|^2,
%    z = y./h = s + n./h leaves independent I and Q noise components each
%    with variance N0/(2x), so both bits experience conditional BER Q(sqrt(2*x*gamma))
%    just like BPSK, and averaging over x gives the exact same integral.
%
% 2) Horizontal gap between 16-QAM and BPSK at BER = 1e-3 in Rayleigh (in dB):
%    At high SNR:
%      Pb_BPSK(gamma)  ≈ 0.25 / gamma
%      Pb_16QAM(gamma) ≈ 0.46875 / gamma
%    For equal BER, gamma_16QAM / gamma_BPSK = 0.46875 / 0.25 = 1.875, which is:
%      10 * log10(1.875) = +2.73 dB (exact curves at BER = 1e-3: ~26.70 dB vs.
%      ~23.97 dB -> +2.73 dB gap).
%    Comparison with AWGN: The Rayleigh gap (+2.73 dB) is SMALLER than the AWGN
%    gap (~3.98 dB at high SNR, ~3.73 dB at 1e-3)!
%
% 3) Number of batches needed at 30 dB (gamma = 1000, Nb = 1.2e6 bits/batch):
%    - BPSK:   Pb ≈ 0.25 / 1000    = 2.50e-4 -> ~300 errors/batch -> 1 batch.
%    - QPSK:   Pb ≈ 0.25 / 1000    = 2.50e-4 -> ~300 errors/batch -> 1 batch.
%    - 16-QAM: Pb ≈ 0.46875 / 1000 = 4.69e-4 -> ~562 errors/batch -> 1 batch.
%    All three schemes finish the 30 dB point on their very first batch!
%
% 4) Does the 16-QAM approximation fit at high SNR?
%    No — unlike AWGN, the simulation sits systematically ~6% above the
%    nearest-neighbour approximation across the entire SNR range (from ~13%
%    at 0 dB down to a limiting asymptote of 1 + 41/675 ≈ 1.061 at high SNR),
%    because Rayleigh averaging turns every higher-distance Q(k*sqrt(0.8*x*gamma))
%    term into an algebraic 1/(k^2 * gamma) tail that never vanishes relative to
%    the k = 1 leading term.
% =========================================================================

Eb = 1;
Nb = 1.2e6;          % Multiple of 12 (fits BPSK, QPSK, and 16-QAM)
maxBits = 3e7;
EbNo_dB_vec = 0:2:30;
numPts = length(EbNo_dB_vec);

schemes = {'bpsk', 'qpsk', 'qam16'};
numSchemes = length(schemes);

ber_sim    = zeros(numSchemes, numPts);
ber_theory = zeros(numSchemes, numPts);
nErr_mat   = zeros(numSchemes, numPts);
nBits_mat  = zeros(numSchemes, numPts);

fprintf('Scheme | Eb/N0 (dB) |  nErrTot  |  nBitsTot  |   Sim BER   |  Theory/Approx\n');
fprintf('---------------------------------------------------------------------------\n');

for s = 1:numSchemes
    scheme = schemes{s};
    for k = 1:numPts
        EbNo_dB = EbNo_dB_vec(k);
        g = 10^(EbNo_dB / 10);
        
        nErrTot = 0;
        nBitsTot = 0;
        
        while nErrTot < 100 && nBitsTot < maxBits
            bits = randi([0 1], 1, Nb);
            x = map_bits(bits, scheme, Eb);
            h = rayleigh_channel(size(x));
            y = add_awgn(h .* x, Eb, EbNo_dB);
            z = equalize_flat(y, h);
            rxBits = demap_symbols(z, scheme, Eb);
            
            [e, ~] = count_errors(bits, rxBits);
            nErrTot = nErrTot + e;
            nBitsTot = nBitsTot + Nb;
        end
        
        nErr_mat(s, k) = nErrTot;
        nBits_mat(s, k) = nBitsTot;
        ber_sim(s, k) = nErrTot / nBitsTot;
        
        if strcmp(scheme, 'qam16')
            ber_theory(s, k) = (3/8) * (1 - sqrt((0.4 * g) / (1 + 0.4 * g)));
        else
            ber_theory(s, k) = 0.5 * (1 - sqrt(g / (1 + g)));
        end
        
        fprintf('%-6s |    %4.1f    | %9d | %10d | %.4e  |   %.4e\n', ...
                upper(scheme), EbNo_dB, nErrTot, nBitsTot, ber_sim(s, k), ber_theory(s, k));
    end
    fprintf('---------------------------------------------------------------------------\n');
end

% Measure 0 dB drift for 16-QAM
drift_0dB_ratio = ber_sim(3, 1) / ber_theory(3, 1);
fprintf('16-QAM @ 0 dB drift: Sim = %.4e vs. Approx = %.4e (ratio = %.4f, +%.2f%%)\n\n', ...
        ber_sim(3, 1), ber_theory(3, 1), drift_0dB_ratio, 100*(drift_0dB_ratio - 1));

ber_sim(ber_sim == 0) = NaN;

% Smooth theoretical curves on finer axis
EbNo_dB_fine = 0:0.2:30;
g_fine = 10.^(EbNo_dB_fine / 10);

th_bpsk_fine  = 0.5 * (1 - sqrt(g_fine ./ (1 + g_fine)));
th_qpsk_fine  = 0.5 * (1 - sqrt(g_fine ./ (1 + g_fine)));
th_qam16_fine = (3/8) * (1 - sqrt((0.4 * g_fine) ./ (1 + 0.4 * g_fine)));
th_awgn_bpsk  = q_func(sqrt(2 * g_fine));

th_all_fine = [th_bpsk_fine; th_qpsk_fine; th_qam16_fine];

colors = lines(3);
markers = {'o', 's', 'd'};
legendEntries = {
    'BPSK Rayleigh (Sim)',   'BPSK Rayleigh Theory', ...
    'QPSK Rayleigh (Sim)',   'QPSK Rayleigh Theory', ...
    '16-QAM Rayleigh (Sim)', '16-QAM Rayleigh Approx', ...
    'BPSK AWGN Theory (Ref)'
};

figure(1);
for s = 1:numSchemes
    semilogy(EbNo_dB_vec, ber_sim(s, :), markers{s}, ...
             'Color', colors(s, :), 'LineWidth', 1.5, 'MarkerSize', 7);
    if s == 1
        hold on;
    end
    semilogy(EbNo_dB_fine, th_all_fine(s, :), '-', ...
             'Color', colors(s, :), 'LineWidth', 1.5);
end
semilogy(EbNo_dB_fine, th_awgn_bpsk, 'k--', 'LineWidth', 1.5);

grid on;
ylim([1e-5 1]);
xlim([0 30]);
xlabel('E_b/N_0 (dB)');
ylabel('Bit Error Rate (BER)');
title('BPSK, QPSK, and 16-QAM Bit Error Rate in Flat Rayleigh Fading');
legend(legendEntries, 'Location', 'southwest');

toc