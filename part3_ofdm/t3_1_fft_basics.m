clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
rng(1);

% =========================================================================
% Predictions Before Running (N = 256 subcarriers):
%
% 1) Power scaling of x = ifft(X) when mean(|X|^2) = 1:
%    MATLAB defines x[n] = (1/N) * sum_{k=0}^{N-1} X[k] * exp(j*2*pi*k*n/N).
%    By Parseval's theorem, sum_{n=0}^{N-1} |x[n]|^2 = (1/N) * sum_{k=0}^{N-1} |X[k]|^2.
%    Dividing both sides by N gives:
%        mean(|x|^2) = (1/N) * mean(|X|^2) = 1 / 256 ≈ 0.00390625.
%    To restore unit time-domain power (mean(|x_norm|^2) = 1), multiply x by
%    sqrt(N) = sqrt(256) = 16.
%
% 2) Round-trip error max(abs(fft(ifft(X)) - X)):
%    Floating-point round-off level (~1e-16 to 1e-15).
%
% 3) Single subcarrier k = 5 (0-based frequency index):
%    Because MATLAB uses 1-based indexing, subcarrier k = 5 is placed at
%    index k + 1 = 6 (X(6) = 1, all other entries 0).
%    Then x(n+1) = (1/N) * exp(1j * 2*pi * 5 * n / N) for n = 0..N-1, and
%    max(abs(x - x_analytic)) will be at floating-point precision (~1e-16).
%
% 4) Noise scaling from time domain w (E[|w|^2] = 1) to frequency domain W = fft(w):
%    MATLAB's unnormalized W[k] = sum_{n=0}^{N-1} w[n] * exp(-j*2*pi*k*n/N) sums N
%    independent zero-mean complex noise samples of unit variance each, so the
%    variances add:
%        E[|W[k]|^2] = sum_{n=0}^{N-1} E[|w[n]|^2] * |exp(-j*2*pi*k*n/N)|^2
%                    = N * 1 = 256.
%    Thus mean(abs(fft(w)).^2) ≈ 256 (an exact factor of N increase).
%
% 5) Per-bin whiteness check across M_trials = 2000 realizations:
%    Each of the 256 bins has E[|W(k)|^2] = 256, and because |W(k)|^2 is
%    exponentially distributed (std = mean = 256), the sample mean over
%    M = 2000 trials has relative std = 1/sqrt(2000) ≈ 2.24%, giving an
%    expected relative spread (max - min)/256 across 256 bins of ~12%.
% =========================================================================

N = 256;

% -------------------------------------------------------------------------
% Check 1: Power scaling of ifft(X)
% -------------------------------------------------------------------------
bits = randi([0 1], 1, N);
X = bpsk_mapper(bits, 1);        % ±1 symbols -> mean(|X|^2) = 1
x = ifft(X);

pwr_X = mean(abs(X).^2);
pwr_x = mean(abs(x).^2);
mult_unit_pwr = sqrt(N);
x_unit = mult_unit_pwr * x;

fprintf('1) Power scaling (N = %d):\n', N);
fprintf('   mean(|X|^2)         = %.6f\n', pwr_X);
fprintf('   mean(|ifft(X)|^2)   = %.8f  (Predicted 1/N = %.8f)\n', pwr_x, 1/N);
fprintf('   Multiplier for unit power = sqrt(N) = %.1f -> mean(|sqrt(N)*x|^2) = %.6f\n\n', ...
        mult_unit_pwr, mean(abs(x_unit).^2));

% -------------------------------------------------------------------------
% Check 2: Round-trip accuracy fft(ifft(X))
% -------------------------------------------------------------------------
roundTripErr = max(abs(fft(ifft(X)) - X));
fprintf('2) Round-trip max(|fft(ifft(X)) - X|) = %.4e\n\n', roundTripErr);

% -------------------------------------------------------------------------
% Check 3: Single subcarrier k = 5 (MATLAB index k + 1 = 6)
% -------------------------------------------------------------------------
k_sub = 5;
X_single = zeros(1, N);
X_single(k_sub + 1) = 1;

x_single = ifft(X_single);
n = 0:(N - 1);
x_analytic = exp(1j * 2 * pi * k_sub * n / N) / N;

singleSubErr = max(abs(x_single - x_analytic));
fprintf('3) Single subcarrier k = %d (MATLAB index %d):\n', k_sub, k_sub + 1);
fprintf('   max(|ifft(X_single) - exp(j*2*pi*k*n/N)/N|) = %.4e\n\n', singleSubErr);

% -------------------------------------------------------------------------
% Check 4 & 5: Noise power scaling & per-bin whiteness check
% -------------------------------------------------------------------------
M_trials = 2000;
w = sqrt(0.5) * (randn(M_trials, N) + 1j * randn(M_trials, N));  % E[|w|^2] = 1
W = fft(w, [], 2);                                                % FFT along rows

pwr_w = mean(abs(w(:)).^2);
pwr_W = mean(abs(W(:)).^2);
bin_pwr = mean(abs(W).^2, 1);

fprintf('4) Noise scaling (E[|w|^2] = 1 -> W = fft(w)):\n');
fprintf('   Time-domain mean(|w|^2)      = %.4f  (Predicted: 1.0000)\n', pwr_w);
fprintf('   Freq-domain mean(|fft(w)|^2) = %.4f  (Predicted: %d.0000, ratio = %.4f)\n\n', ...
        pwr_W, N, pwr_W / pwr_w);

fprintf('5) Per-bin whiteness check (256 bins, M = %d trials):\n', M_trials);
fprintf('   min(bin_pwr) = %.2f | max(bin_pwr) = %.2f | relative spread (max-min)/256 = %.2f%%\n', ...
        min(bin_pwr), max(bin_pwr), 100 * (max(bin_pwr) - min(bin_pwr)) / N);