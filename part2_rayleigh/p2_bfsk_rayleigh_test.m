clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
rng(1);

% =========================================================================
% Predictions Before Running (Eb = 1, N = 1e6 BPSK symbols):
%
% 1) Test 1 — Noiseless Rayleigh fading (y = h .* x, z = equalize_flat(y, h)):
%    - nErr: Exactly 0 errors (BER = 0).
%    - max(abs(z - x)): Floating-point round-off level (~1e-15), since
%      (h .* x) ./ h recovers x up to IEEE-754 double-precision rounding.
%
% 2) Test 2 — AWGN sanity check (h = ones(size(x)), Eb/N0 = 6 dB):
%    - Predicted BER: ~2.39e-3 (matching T1.4 BPSK at 6 dB: Q(sqrt(2*10^0.6))
%      = Q(2.8217) ≈ 2.388e-3, ~2,388 errors out of 1e6 bits).
%
% 3) Test 3 — Flat Rayleigh fading at nominal Eb/N0 = 10 dB:
%    - Deep-fade fraction: Symbols with |h|^2 < 0.1 suffer at least a 10 dB
%      drop in instantaneous SNR, pulling their effective Eb/N0 below 0 dB
%      (where T1.4 BPSK BER >= 0.0786). Since P(|h|^2 < 0.1) = 1 - exp(-0.1)
%      ≈ 0.0952 (~9.5% of symbols), a lower bound on the average BER is:
%        BER_rayleigh(10 dB) > 0.0952 * 0.0786 ≈ 7.5e-3 (order of 1e-2).
%      (Exact Rayleigh BPSK theory at 10 dB is ~2.33e-2, which is ~6,000x
%      — nearly 4 orders of magnitude — worse than the AWGN BER of 3.87e-6!)
% =========================================================================

Eb = 1;
N = 1e6;
bits = randi([0 1], 1, N);
x = map_bits(bits, 'bpsk', Eb);

% -------------------------------------------------------------------------
% Test 1: Noiseless Rayleigh Fading
% -------------------------------------------------------------------------
h_ray1 = rayleigh_channel(size(x));
assert(isequal(size(h_ray1), size(x)), 'Channel size mismatch with x!');

y1 = h_ray1 .* x;
z1 = equalize_flat(y1, h_ray1);
rxBits1 = demap_symbols(z1, 'bpsk', Eb);

[nErr1, ber1] = count_errors(bits, rxBits1);
maxErr1 = max(abs(z1 - x));

fprintf('Test 1 (Noiseless Rayleigh): nErr = %d | BER = %.4e | max(|z - x|) = %.4e\n', ...
        nErr1, ber1, maxErr1);

% -------------------------------------------------------------------------
% Test 2: Sanity Link to Part 1 (h = ones, AWGN at 6 dB)
% -------------------------------------------------------------------------
h_ones = ones(size(x));
y2 = add_awgn(h_ones .* x, Eb, 6);
z2 = equalize_flat(y2, h_ones);
rxBits2 = demap_symbols(z2, 'bpsk', Eb);

[nErr2, ber2] = count_errors(bits, rxBits2);
ber2_theory = q_func(sqrt(2 * 10^(6 / 10)));

fprintf('Test 2 (h = ones @ 6 dB):    nErr = %d | BER = %.4e (AWGN Theory = %.4e)\n', ...
        nErr2, ber2, ber2_theory);

% -------------------------------------------------------------------------
% Test 3: Flat Rayleigh Fading at 10 dB
% -------------------------------------------------------------------------
h_ray3 = rayleigh_channel(size(x));
assert(isequal(size(h_ray3), size(x)), 'Channel size mismatch with x!');

y3 = add_awgn(h_ray3 .* x, Eb, 10);
z3 = equalize_flat(y3, h_ray3);
rxBits3 = demap_symbols(z3, 'bpsk', Eb);

[nErr3, ber3] = count_errors(bits, rxBits3);
ber_awgn_10dB = q_func(sqrt(2 * 10^(10 / 10)));
deep_fade_10dB = mean(abs(h_ray3).^2 < 0.1);

fprintf('Test 3 (Rayleigh @ 10 dB):   nErr = %d | BER = %.4e (AWGN @ 10 dB = %.4e, ratio = %.0fx)\n', ...
        nErr3, ber3, ber_awgn_10dB, ber3 / ber_awgn_10dB);
fprintf('   -> Fraction of symbols in deep fade (|h|^2 < 0.1): %.4f (%.2f%%)\n', ...
        deep_fade_10dB, 100 * deep_fade_10dB);