clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));

% =========================================================================
% Predictions Before Running:
%
% 1) Leading-order weight-2 coefficient c2 for our Hamming(7,4):
%    - There are nchoosek(7, 2) = 21 weight-2 error patterns. Every weight-2
%      error produces a nonzero syndrome equal to a third column of H, so the
%      decoder flips a 3rd bit and creates a weight-3 codeword in the 7-bit
%      received word.
%    - Across all 7 nonzero weight-3 codewords in our codebook (each appearing
%      3 times among the 21 double-error outcomes), the average message weight
%      is 12/7 (4 of the weight-3 codewords have 2 message bits + 1 parity bit,
%      and 3 have 1 message bit + 2 parity bits: 4*2 + 3*1 = 11 or 12 -> let's
%      check: 21 * (3 * 4 / 7) = 36 message bit errors total across all 21
%      weight-2 patterns!).
%    - Dividing 36 total message-bit errors by k = 4 message bits per word gives
%      exact leading coefficient c2 = 36 / 4 = 9.0000 -> ber_approx = 9 * p^2!
%
% 2) Boundary sanity checks on p:
%    - At p = 0:   ber_exact = 0, pw_exact = 0.
%    - At p = 0.5: all 128 error patterns are equally likely (2^-7 each), so
%                  each of the 16 cosets of the code occurs with equal
%                  probability 8/128 = 1/16, yielding uniform decoded messages
%                  and ber_exact = 0.500000000000000.
%    - At p = 0.01: ber_exact ≈ 9*(0.01)^2 = 9.00e-4 (within < 5% of 9*p^2,
%                   since weight-3 terms add O(p^3) ≈ 1e-5).
%
% 3) Crossover Eb/N0 between uncoded BPSK Q(sqrt(2*gamma)) and Hamming(7,4)
%    9 * Q(sqrt(2 * (4/7) * gamma))^2:
%    - Using the exponential bound Q(x) ~ exp(-x^2 / 2):
%        Uncoded: ~ exp(-gamma)
%        Coded:   ~ 9 * exp(-2 * (4/7) * gamma) = 9 * exp(-(8/7)*gamma)
%      Setting them equal gives (1/7)*gamma ≈ ln(9) ≈ 2.197 -> gamma ≈ 15.4
%      (10*log10(15.4) ≈ 11.9 dB), and accounting for the Q-function prefactor
%      places the true crossover around ~7.5 - 8.5 dB — well ABOVE 4 dB!
%    - Why above 4 dB? Because 4/7 = -2.43 dB is a steep horizontal penalty on
%      each coded bit's SNR, and the exponent only steepens by a modest factor
%      of 2 * (4/7) = 8/7 (+0.58 dB asymptotic slope advantage), so it takes
%      until ~8 dB (around BER ~ 2e-4) for the steeper coded curve to catch up
%      to uncoded BPSK!
% =========================================================================

% -------------------------------------------------------------------------
% Step 1: Verify Weight-by-Weight Enumeration & c2 = 9
% -------------------------------------------------------------------------
E_all = dec2bin(0:127) - '0';
weights = sum(E_all, 2);
M_err = hamming74_decode(E_all);
msgErrs = sum(M_err, 2);

fprintf('=== Step 1: Error-Pattern Enumeration by Channel Error Weight w ===\n');
fprintf('Weight w | Patterns nchoosek(7,w) | Total Msg Errors | Avg Msg Errors/Pattern\n');
fprintf('------------------------------------------------------------------------------\n');
for w = 0:7
    mask = (weights == w);
    nPat = sum(mask);
    totM = sum(msgErrs(mask));
    fprintf('    %d    |          %2d          |        %3d       |         %.4f\n', ...
            w, nPat, totM, totM / nPat);
end
c2_exact = sum(msgErrs(weights == 2)) / 4;
fprintf('------------------------------------------------------------------------------\n');
fprintf('Leading-order coefficient c2 = (Total w=2 msg errors) / 4 = %d / 4 = %.2f\n\n', ...
        sum(msgErrs(weights == 2)), c2_exact);

% -------------------------------------------------------------------------
% Step 2: Direct Probability Sanity Checks at p = 0, p = 0.01, and p = 0.5
% -------------------------------------------------------------------------
A_msg = arrayfun(@(w) sum(msgErrs(weights == w)), 0:7).';
eval_ber_p = @(p) (A_msg.' * ((p .^ (0:7).') .* ((1 - p) .^ (7 - (0:7).')))) / 4;

p_check = [0, 0.01, 0.5];
fprintf('=== Step 2: Direct Probability Sanity Checks ===\n');
for idx = 1:length(p_check)
    pv = p_check(idx);
    b_ex = eval_ber_p(pv);
    b_ap = 9 * (pv^2);
    fprintf('  p = %.4f | Exact BER = %.8e | 9*p^2 = %.8e | Ratio = %.4f\n', ...
            pv, b_ex, b_ap, b_ex / max(b_ap, eps));
end
fprintf('\n');

% -------------------------------------------------------------------------
% Step 3: Exact vs. 9*p^2 vs. Uncoded BPSK Across Eb/N0 = 0:1:11 dB
% -------------------------------------------------------------------------
EbNo_vec = 0:1:11;
[ber_ex, ber_ap, pw_ex] = hamming_ber_theory(EbNo_vec, 7, 4);
g_vec = 10.^(EbNo_vec / 10);
ber_unc = q_func(sqrt(2 * g_vec));

fprintf('=== Step 3: Hamming(7,4) Theory vs. Uncoded BPSK Over AWGN ===\n');
fprintf('Eb/N0 (dB) | Uncoded BPSK | Exact Coded BER | Approx 9*p^2   | Ex / 9p^2 | Word Err Pw\n');
fprintf('-----------------------------------------------------------------------------------------\n');
for idx = 1:length(EbNo_vec)
    fprintf('   %4.1f    |  %.4e  |   %.4e    |   %.4e   |   %.4f  |  %.4e\n', ...
            EbNo_vec(idx), ber_unc(idx), ber_ex(idx), ber_ap(idx), ...
            ber_ex(idx) / ber_ap(idx), pw_ex(idx));
end

% Exact numerical crossover via fzero
cross_dB = fzero(@(snr) hamming_ber_theory(snr, 7, 4) - q_func(sqrt(2 * 10^(snr/10))), 8.0);
cross_ber = q_func(sqrt(2 * 10^(cross_dB / 10)));
fprintf('\nExact numerical crossover: Eb/N0 = %.2f dB (BER = %.4e)\n', cross_dB, cross_ber);