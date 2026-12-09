clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
rng(1);

% =========================================================================
% Predictions Before Running (N = 1e6 samples, h = hI + 1j*hQ, var(hI)=var(hQ)=0.5):
%
% 1) mean(abs(h).^2):
%    Prediction: 1.0000.
%    Reason: E[|h|^2] = E[hI^2 + hQ^2] = Var(hI) + Var(hQ) = 0.5 + 0.5 = 1.
%
% 2) mean(abs(h)):
%    Prediction: sqrt(pi) / 2 ≈ 0.8862.
%    Derivation: With sigma^2 = 0.5 per real dimension, the Rayleigh envelope
%    r = |h| has PDF f_R(r) = (r / sigma^2)*exp(-r^2 / (2*sigma^2)) = 2*r*exp(-r^2)
%    for r >= 0. Integrating by parts:
%      E[|h|] = int_0^inf r * (2*r*exp(-r^2)) dr
%             = [-r*exp(-r^2)]_0^inf + int_0^inf exp(-r^2) dr
%             = 0 + sqrt(pi)/2 ≈ 0.886227.
%
% 3) Deep fades fraction (|h|^2 < 0.01):
%    Prediction: 1 - exp(-0.01) ≈ 0.00995 ≈ 0.01 (1.00%).
%    Reason: X = |h|^2 = hI^2 + hQ^2 is exponentially distributed with mean 1
%    (PDF f_X(x) = exp(-x), CDF F_X(x) = 1 - exp(-x) for x >= 0).
% =========================================================================

N = 1e6;
h = rayleigh_channel([1, N]);

mag = abs(h);
pwr = mag.^2;
ang = angle(h);

mean_pwr = mean(pwr);
mean_mag = mean(mag);
eps_fade = 0.01;
deep_fade_frac = mean(pwr < eps_fade);

fprintf('1) mean(|h|^2)        = %.6f  (Predicted: 1.000000)\n', mean_pwr);
fprintf('2) mean(|h|)          = %.6f  (Predicted: %.6f)\n', mean_mag, sqrt(pi)/2);
fprintf('3) P(|h|^2 < %.2f)    = %.6f  (Predicted: %.6f)\n', ...
        eps_fade, deep_fade_frac, 1 - exp(-eps_fade));

% Plots: Envelope PDF and Phase PDF
figure(1);
subplot(2, 1, 1);
histogram(mag, 100, 'Normalization', 'pdf'); hold on;
r_grid = linspace(0, 4, 400);
f_rayleigh = 2 * r_grid .* exp(-r_grid.^2);
plot(r_grid, f_rayleigh, 'r-', 'LineWidth', 2);
grid on;
xlabel('Envelope |h|');
ylabel('Probability Density');
title('Rayleigh Channel Envelope |h| vs. Theoretical PDF f(r) = 2r e^{-r^2}');
legend('Simulated |h|', 'Theory: 2r e^{-r^2}', 'Location', 'northeast');

subplot(2, 1, 2);
histogram(ang, 100, 'Normalization', 'pdf', 'BinLimits', [-pi pi]); hold on;
yline(1 / (2 * pi), 'r-', 'LineWidth', 2);
grid on;
xlim([-pi, pi]);
ylim([0, 0.25]);
xlabel('Phase \angleh (rad)');
ylabel('Probability Density');
title('Rayleigh Channel Phase \angleh vs. Uniform(- \pi, \pi] PDF');
legend('Simulated \angleh', 'Theory: 1 / (2\pi)', 'Location', 'northeast');