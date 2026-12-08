clc; clear; close all;
addpath('../common');
rng(1);
tic

% =========================================================================
% Predictions Before Running (Nb = 1.2e6, maxBits = 3e7, EbNo = 0:1:10 dB):
%
% 1) Total run time:
%    - 16-QAM and 8-PSK finish all 11 points in 1 batch each (22 batches total).
%    - BPSK and QPSK need 1 batch for 0..7 dB (16 batches), 1 batch at 8 dB
%      (Pb ≈ 1.91e-4 -> ~229 errors), 3 batches at 9 dB (Pb ≈ 3.36e-5 -> ~40
%      errors/batch -> 3.6e6 bits), and ~21-22 batches at 10 dB
%      (Pb ≈ 3.87e-6 -> ~4.6 errors/batch -> ~2.52e7-2.64e7 bits).
%    - Total across all 4 schemes ≈ 88-90 batches. At ~0.055 s per 1.2e6-bit
%      batch, total run time is roughly 5-6 seconds.
%
% 2) At which Eb/N0 BPSK first needs more than one batch:
%    - At 8 dB, Pb ≈ 1.91e-4 gives ~229 errors in 1.2e6 bits (>= 100).
%    - At 9 dB, Pb ≈ 3.36e-5 gives ~40 errors in 1.2e6 bits (< 100), so 9 dB
%      is the first point requiring multiple batches (3 batches = 3.6e6 bits).
%
% 3) Whether any 8-PSK or 16-QAM point hits the 3e7 bit cap:
%    - No. At 10 dB (Eb/N0 = 10), 8-PSK has Pb ≈ (2/3)*Q(sqrt(60)*sin(pi/8))
%      = (2/3)*Q(2.964) ≈ 1.01e-3 (~1,210 errors in 1 batch), and 16-QAM has
%      Pb ≈ (3/4)*Q(sqrt(8)) = (3/4)*Q(2.828) ≈ 1.75e-3 (~2,100 errors in
%      1 batch), so both exceed 100 errors on their first batch at every SNR.
% =========================================================================

Eb = 1;
Nb = 1.2e6;          % Batch size (multiple of 12 for BPSK, QPSK, 8-PSK, 16-QAM)
maxBits = 3e7;       % Cap on total simulated bits per SNR point
EbNo_dB_vec = 0:1:10;
numPts = length(EbNo_dB_vec);

schemes = {'bpsk', 'qpsk', 'psk8', 'qam16'};
numSchemes = length(schemes);

ber_sim = zeros(numSchemes, numPts);
nErr_mat = zeros(numSchemes, numPts);
nBits_mat = zeros(numSchemes, numPts);

fprintf('Scheme | Eb/N0 (dB) |  nErrTot  |  nBitsTot  |   BER_sim  \n');
fprintf('------------------------------------------------------------\n');

for s = 1:numSchemes
    scheme = schemes{s};
    for k = 1:numPts
        EbNo_dB = EbNo_dB_vec(k);
        
        nErrTot = 0;
        nBitsTot = 0;
        
        while nErrTot < 100 && nBitsTot < maxBits
            bits = randi([0 1], 1, Nb);
            x = map_bits(bits, scheme, Eb);
            y = add_awgn(x, Eb, EbNo_dB);
            rxBits = demap_symbols(y, scheme, Eb);
            
            [nErr, ~] = count_errors(bits, rxBits);
            nErrTot = nErrTot + nErr;
            nBitsTot = nBitsTot + Nb;
        end
        
        nErr_mat(s, k) = nErrTot;
        nBits_mat(s, k) = nBitsTot;
        ber_sim(s, k) = nErrTot / nBitsTot;
        
        fprintf('%-6s |    %4.1f    | %9d | %10d | %.4e\n', ...
                upper(scheme), EbNo_dB, nErrTot, nBitsTot, ber_sim(s, k));
    end
    fprintf('------------------------------------------------------------\n');
end

% Replace any zero BER values with NaN so semilogy skips them cleanly
ber_sim(ber_sim == 0) = NaN;

% Smooth theoretical / approximation curves on finer axis
EbNo_dB_fine = 0:0.1:10;
EbNo_lin_fine = 10.^(EbNo_dB_fine / 10);

ber_theory = zeros(numSchemes, length(EbNo_dB_fine));
ber_theory(1, :) = q_func(sqrt(2 * EbNo_lin_fine));                        % BPSK exact
ber_theory(2, :) = q_func(sqrt(2 * EbNo_lin_fine));                        % QPSK exact
ber_theory(3, :) = (2/3) * q_func(sqrt(6 * EbNo_lin_fine) * sin(pi / 8));  % 8-PSK approx
ber_theory(4, :) = (3/4) * q_func(sqrt(0.8 * EbNo_lin_fine));              % 16-QAM approx

% Plot all 4 simulations (markers) and 4 theory curves (lines)
colors = lines(4);
markers = {'o', 's', '^', 'd'};
legendEntries = {
    'BPSK Sim',   'BPSK Theory: Q(\surd(2E_b/N_0))', ...
    'QPSK Sim',   'QPSK Theory: Q(\surd(2E_b/N_0))', ...
    '8-PSK Sim',  '8-PSK Approx: (2/3)Q(\surd(6E_b/N_0)sin(\pi/8))', ...
    '16-QAM Sim', '16-QAM Approx: (3/4)Q(\surd(0.8E_b/N_0))'
};

figure(1);
for s = 1:numSchemes
    semilogy(EbNo_dB_vec, ber_sim(s, :), markers{s}, ...
             'Color', colors(s, :), 'LineWidth', 1.5, 'MarkerSize', 7);
    if s == 1
        hold on;
    end
    semilogy(EbNo_dB_fine, ber_theory(s, :), '-', ...
             'Color', colors(s, :), 'LineWidth', 1.5);
end

grid on;
ylim([1e-6 1]);
xlim([0 10]);
xlabel('E_b/N_0 (dB)');
ylabel('Bit Error Rate (BER)');
title('BER vs. E_b/N_0 in AWGN: BPSK, QPSK, 8-PSK, and 16-QAM');
legend(legendEntries, 'Location', 'southwest');

toc

% =========================================================================
% Comments on the Results:
% 1) Ranking at BER = 1e-3 (best/leftmost to worst/rightmost): BPSK and QPSK tie
%    at ~6.79 dB, followed by 8-PSK at ~10.0 dB (+3.2 dB penalty), and 16-QAM
%    at ~10.52 dB (+3.73 dB penalty relative to BPSK/QPSK). The approximation's
%    prefactor (2/3 vs 1) shifts the 8-PSK curve slightly left at finite SNR, so
%    the gap to QPSK is ~3.2 dB at BER = 1e-3 and only reaches its asymptotic
%    3.57 dB value as BER -> 0.
% 2) QPSK achieves the exact same BER as BPSK at a given Eb/N0 because QPSK splits
%    symbol energy equally across two orthogonal I and Q channels (Eb per axis),
%    each seeing independent AWGN of variance N0/2 identical to standalone BPSK.
% 3) Packing more bits per symbol (k = 1 -> 2 -> 3 -> 4) increases throughput
%    without requiring extra bandwidth at a fixed symbol rate (or equivalently,
%    reduces the required bandwidth at a fixed bit rate), at the cost of packing
%    constellation points closer together and requiring higher Eb/N0 to hold the
%    same BER (except moving from k = 1 to k = 2, which gains an orthogonal axis
%    for free).
% 4) The 8-PSK and 16-QAM approximations match simulation tightly at high SNR (>= 8 dB)
%    where nearest-neighbour single-bit errors dominate, but slightly undercount BER
%    at low SNR (e.g., 0 dB) because non-adjacent symbol crossings and multi-bit
%    error events ignored by the nearest-neighbour bound become non-negligible.
% =========================================================================