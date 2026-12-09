clc; clear; close all;
addpath(fullfile('../common'));
rng(1);
tic

% =========================================================================
% 1) Closed-Form Derivation of Rayleigh Fading BPSK BER:
%    We evaluate the average BER over exponential channel power x = |h|^2:
%        Pb(gamma) = int_0^inf Q(sqrt(2 * gamma * x)) * exp(-x) dx
%
%    Integrating by parts: let u = Q(sqrt(2 * gamma * x)) and dv = exp(-x) dx.
%      - Since d/dz Q(z) = -(1/sqrt(2*pi)) * exp(-z^2 / 2), by the chain rule:
%          du = -(1/sqrt(2*pi)) * exp(-gamma * x) * (gamma / sqrt(2 * gamma * x)) dx
%             = -(1/2) * sqrt(gamma / pi) * x^(-1/2) * exp(-gamma * x) dx
%      - And v = -exp(-x).
%      - Boundary term: [ -Q(sqrt(2*gamma*x)) * exp(-x) ]_0^inf = 0 - (-Q(0)*1) = 1/2.
%
%    Substituting into u*v|_0^inf - int_0^inf v du:
%        Pb(gamma) = 1/2 - (1/2) * sqrt(gamma / pi) * int_0^inf x^(-1/2) * exp(-(1 + gamma)*x) dx
%
%    Substitute t = (1 + gamma)*x  =>  x = t / (1 + gamma),  dx = dt / (1 + gamma):
%        int_0^inf x^(-1/2) * exp(-(1 + gamma)*x) dx
%          = (1 + gamma)^(-1/2) * int_0^inf t^(-1/2) * exp(-t) dt
%          = (1 + gamma)^(-1/2) * Gamma(1/2)
%          = sqrt(pi / (1 + gamma))
%
%    Therefore, the exact closed-form Rayleigh BPSK BER is:
%        Pb(gamma) = 1/2 * ( 1 - sqrt(gamma / (1 + gamma)) )
%
%    High-SNR Expansion (gamma >> 1):
%        sqrt(gamma / (1 + gamma)) = (1 + 1/gamma)^(-1/2)
%                                  = 1 - 1/(2*gamma) + 3/(8*gamma^2) - ...
%        Pb(gamma) ≈ (1/2) * (1 / (2*gamma)) = 1 / (4 * gamma)
%
%    Slope Implication in dB:
%        Since Pb(gamma) ∝ 1 / gamma = 10^(-gamma_dB / 10), taking log10(Pb)
%        gives log10(Pb) ≈ -log10(4) - gamma_dB / 10. Every +10 dB increase in
%        Eb/N0 reduces BER by exactly 1 decade (slope = -1 decade per 10 dB,
%        or -0.1 decades/dB), a straight line on a semilog plot rather than
%        the steep waterfall curve of AWGN.
% =========================================================================

% =========================================================================
% 2) Predictions Before Running (Eb = 1, Nb = 1.2e6, maxBits = 3e7, 0:2:30 dB):
%
%    - Eb/N0 at which Rayleigh BPSK reaches BER = 1e-3 (and gap to AWGN):
%      Using high-SNR formula 1 / (4*gamma) = 1e-3 -> gamma = 250 ->
%      10*log10(250) = 23.98 dB (exact closed form gives gamma = 249.5 -> 23.97 dB).
%      Gap to AWGN (6.79 dB) = 23.97 - 6.79 = +17.18 dB (~17.2 dB penalty!).
%
%    - BER at 20 dB and 30 dB (from high-SNR form Pb ≈ 1 / (4*gamma)):
%      * At 20 dB (gamma = 100): Pb ≈ 1 / (4 * 100)  = 2.50e-3 (exact: 2.48e-3).
%      * At 30 dB (gamma = 1000): Pb ≈ 1 / (4 * 1000) = 2.50e-4 (exact: 2.50e-4).
%
%    - Number of batches needed at 30 dB (Nb = 1.2e6 bits/batch):
%      Expected errors in 1 batch = 1.2e6 * 2.50e-4 ≈ 300 errors (>= 100), so
%      the 30 dB point finishes in just 1 batch (1.2e6 bits)!
%
%    - Optional deep-fade error concentration at 10 dB (|h|^2 < 0.1):
%      At 10 dB (gamma = 10), overall BER is ~2.33e-2. Symbols with |h|^2 < 0.1
%      occur with probability 1 - exp(-0.1) ≈ 9.52%, and their average conditional
%      BER across [0, 0.1] is ~0.205, contributing ~0.0952 * 0.205 ≈ 1.95e-2 to
%      the total BER. Thus ~1.95e-2 / 2.33e-2 ≈ 84% of all bit errors at 10 dB
%      come from just the ~9.5% of symbols in deep fades (|h|^2 < 0.1).
% =========================================================================

Eb = 1;
Nb = 1.2e6;
maxBits = 3e7;
EbNo_dB_vec = 0:2:30;
numPts = length(EbNo_dB_vec);

ber_sim = zeros(1, numPts);
ber_closed = zeros(1, numPts);
ber_num = zeros(1, numPts);
nErr_vec = zeros(1, numPts);
nBits_vec = zeros(1, numPts);

fprintf('Eb/N0 (dB) |  nErrTot  |  nBitsTot  |   Sim BER   | Closed Form | Numeric Int\n');
fprintf('------------------------------------------------------------------------------\n');

for k = 1:numPts
    EbNo_dB = EbNo_dB_vec(k);
    g = 10^(EbNo_dB / 10);
    
    nErrTot = 0;
    nBitsTot = 0;
    
    while nErrTot < 100 && nBitsTot < maxBits
        bits = randi([0 1], 1, Nb);
        x = bpsk_mapper(bits, Eb);
        h = rayleigh_channel(size(x));
        y = add_awgn(h .* x, Eb, EbNo_dB);
        z = equalize_flat(y, h);
        rxBits = bpsk_demapper(z);
        
        [e, ~] = count_errors(bits, rxBits);
        nErrTot = nErrTot + e;
        nBitsTot = nBitsTot + Nb;
    end
    
    nErr_vec(k) = nErrTot;
    nBits_vec(k) = nBitsTot;
    ber_sim(k) = nErrTot / nBitsTot;
    
    % Closed-form Rayleigh BPSK theory
    ber_closed(k) = 0.5 * (1 - sqrt(g / (1 + g)));
    
    % Independent numeric integral check
    ber_num(k) = integral(@(x) q_func(sqrt(2 * g * x)) .* exp(-x), 0, Inf);
    
    fprintf('   %4.1f    | %9d | %10d | %.4e  | %.4e  | %.4e\n', ...
            EbNo_dB, nErrTot, nBitsTot, ber_sim(k), ber_closed(k), ber_num(k));
end

ber_sim(ber_sim == 0) = NaN;

% Smooth theoretical curves on finer axis
EbNo_dB_fine = 0:0.2:30;
g_fine = 10.^(EbNo_dB_fine / 10);
ber_rayleigh_fine = 0.5 * (1 - sqrt(g_fine ./ (1 + g_fine)));
ber_awgn_fine     = q_func(sqrt(2 * g_fine));

figure(1);
semilogy(EbNo_dB_vec, ber_sim, 'o', 'LineWidth', 1.5, 'MarkerSize', 7);
hold on;
semilogy(EbNo_dB_fine, ber_rayleigh_fine, '-', 'LineWidth', 1.5);
semilogy(EbNo_dB_fine, ber_awgn_fine, '--', 'LineWidth', 1.5);
grid on;
ylim([1e-5 1]);
xlim([0 30]);
xlabel('E_b/N_0 (dB)');
ylabel('Bit Error Rate (BER)');
title('BPSK Bit Error Rate: Flat Rayleigh Fading vs. AWGN');
legend('Rayleigh BPSK (Sim)', 'Rayleigh Theory: 0.5(1 - \surd(\gamma/(1+\gamma)))', ...
       'AWGN Theory: Q(\surd(2\gamma))', 'Location', 'southwest');

% =========================================================================
% Optional TA Analysis at Eb/N0 = 10 dB: Fraction of Errors in Deep Fades
% =========================================================================
bits10 = randi([0 1], 1, Nb);
x10 = bpsk_mapper(bits10, Eb);
h10 = rayleigh_channel(size(x10));
y10 = add_awgn(h10 .* x10, Eb, 10);
z10 = equalize_flat(y10, h10);
rxBits10 = bpsk_demapper(z10);

errMask  = (bits10 ~= rxBits10);
deepMask = (abs(h10).^2 < 0.1);

fracDeepSymbols = mean(deepMask);
fracDeepErrors  = sum(errMask & deepMask) / sum(errMask);

fprintf('\nDeep-Fade Error Analysis @ 10 dB (threshold |h|^2 < 0.1):\n');
fprintf('  Fraction of symbols in deep fade: %.4f (%.2f%%)\n', fracDeepSymbols, 100 * fracDeepSymbols);
fprintf('  Fraction of total errors in deep fade: %.4f (%.2f%%)\n', fracDeepErrors, 100 * fracDeepErrors);

toc