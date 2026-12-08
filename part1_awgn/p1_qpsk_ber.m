clc; clear; close all;
addpath('../common');
rng(1);
tic

% =========================================================================
% Predictions before running (Eb = 1, Es = 2*Eb = 2):
% - mean(abs(x).^2): Each symbol is (±1 ± 1j), so |x|^2 = 1^2 + 1^2 = 2 = Es = 2*Eb.
% - QPSK BER curve vs. BPSK: QPSK BER sits directly ON TOP of the BPSK BER curve
%   when plotted against Eb/N0.
% =========================================================================

Eb = 1;
Es = 2 * Eb;
N = 1e6;

% Noiseless round-trip verification
testBits = randi([0 1], 1, N);
testSyms = qpsk_mapper(testBits, Es);
[nErr0, ber0] = count_errors(testBits, qpsk_demapper(testSyms));
fprintf('Noiseless check -> mean(|x|^2) = %.4f | nErr = %d | BER = %.4e\n\n', ...
        mean(abs(testSyms).^2), nErr0, ber0);

EbNo_dB_vec = 0:1:8;
numPts = length(EbNo_dB_vec);

nErr_vec = zeros(1, numPts);
ber_qpsk_sim = zeros(1, numPts);
ber_bpsk_sim = zeros(1, numPts);

fprintf('Eb/N0 (dB) | QPSK nErr | QPSK BER   | BPSK BER  \n');
fprintf('------------------------------------------------\n');

for k = 1:numPts
    EbNo_dB = EbNo_dB_vec(k);
    bits = randi([0 1], 1, N);
    
    % QPSK simulation (note: add_awgn takes Eb, not Es)
    x_qpsk = qpsk_mapper(bits, Es);
    y_qpsk = add_awgn(x_qpsk, Eb, EbNo_dB);
    rxBits_qpsk = qpsk_demapper(y_qpsk);
    [nErr_vec(k), ber_qpsk_sim(k)] = count_errors(bits, rxBits_qpsk);
    
    % BPSK simulation for comparison
    x_bpsk = bpsk_mapper(bits, Eb);
    y_bpsk = add_awgn(x_bpsk, Eb, EbNo_dB);
    rxBits_bpsk = bpsk_demapper(y_bpsk);
    [~, ber_bpsk_sim(k)] = count_errors(bits, rxBits_bpsk);
    
    fprintf('   %4.1f    | %9d | %.4e | %.4e\n', ...
            EbNo_dB, nErr_vec(k), ber_qpsk_sim(k), ber_bpsk_sim(k));
end

% Smooth BPSK/QPSK theoretical BER curve
EbNo_dB_fine = 0:0.1:10;
EbNo_lin_fine = 10.^(EbNo_dB_fine / 10);
ber_theory = q_func(sqrt(2 * EbNo_lin_fine));

% Plot QPSK simulation, BPSK simulation, and Theory together
figure(1);
semilogy(EbNo_dB_vec, ber_qpsk_sim, 'o', 'LineWidth', 1.5, 'MarkerSize', 8);
hold on;
semilogy(EbNo_dB_vec, ber_bpsk_sim, 's', 'LineWidth', 1.5, 'MarkerSize', 6);
semilogy(EbNo_dB_fine, ber_theory, '-', 'LineWidth', 1.5);
grid on;
ylim([1e-5 1]);
xlabel('E_b/N_0 (dB)');
ylabel('Bit Error Rate (BER)');
title('QPSK vs. BPSK Bit Error Rate in AWGN');
legend('QPSK Simulated', 'BPSK Simulated', 'Theoretical BER: Q(\surd(2E_b/N_0))', 'Location', 'southwest');

toc