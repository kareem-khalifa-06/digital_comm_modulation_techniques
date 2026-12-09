clc; clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
rng(1);
tic

% =========================================================================
% Periodogram PSD Normalization Derivation (Parseval's Theorem):
%   For a discrete segment x[n] of length L sampled at fs = Ns / Tb, the
%   time-domain average power is P_avg = (1/L) * sum_{n=0}^{L-1} |x[n]|^2.
%   By Parseval's theorem for unnormalized X = fft(x):
%       sum_{n=0}^{L-1} |x[n]|^2 = (1/L) * sum_{k=0}^{L-1} |X[k]|^2
%   Substituting gives P_avg = sum_{k=0}^{L-1} (|X[k]|^2 / (L*fs)) * df,
%   where df = fs / L. Thus the two-sided periodogram PSD estimate is:
%       S_hat(f_k) = |X[k]|^2 / (L * fs)
% =========================================================================

% =========================================================================
% Coherent Continuous PSD & Discrete Spectral Line Derivations:
%   1) Continuous PSD: Decompose each bit waveform into mean +/- half-difference:
%        p_mean(t) = (p1(t) + p2(t))/2,   p_diff(t) = (p1(t) - p2(t))/2
%      With u = f*Tb and A = sqrt(2*Eb/Tb):
%        P1(f) = A*Tb * sinc(u + 0.5) * exp(-j*pi*(u + 0.5))
%        P2(f) = A*Tb * sinc(u - 0.5) * exp(-j*pi*(u - 0.5))
%      Note that exp(-j*pi*(u ± 0.5)) = ∓j * exp(-j*pi*u) and
%      sinc(u ± 0.5) = sin(pi*(u ± 0.5)) / (pi*(u ± 0.5)) = ±cos(pi*u) / (pi*(u ± 0.5)).
%      Therefore:
%        P1(f) = -j * A * Tb * exp(-j*pi*u) * cos(pi*u) / (pi*(u + 0.5))
%        P2(f) = -j * A * Tb * exp(-j*pi*u) * cos(pi*u) / (pi*(u - 0.5))
%      Subtracting before squaring:
%        P1(f) - P2(f) = -j * A * Tb * exp(-j*pi*u) * (cos(pi*u)/pi) * [1/(u+0.5) - 1/(u-0.5)]
%                      = +j * A * Tb * exp(-j*pi*u) * cos(pi*u) / (pi * (u^2 - 0.25))
%      Thus the continuous PSD S_cont(f) = (1/Tb) * |P1(f) - P2(f)|^2 / 4 is:
%        S_cont(u) = (Eb / 2) * cos^2(pi*u) / (pi^2 * (u^2 - 0.25)^2)
%      At u = 0, cos(0) = 1 and (u^2 - 0.25)^2 = 1/16, giving peak S_cont(0) = 8*Eb / pi^2.
%      Normalizing to S_cont(0):
%        S_cont(u) / S_cont(0) = cos^2(pi*u) / (16 * (u^2 - 0.25)^2)
%      Evaluated at integer u = ±1, ±2, ±3:
%        - u = ±1: 1 / (16 * 0.75^2)   = 1 / 9    -> -9.54 dB
%        - u = ±2: 1 / (16 * 3.75^2)   = 1 / 225  -> -23.52 dB
%        - u = ±3: 1 / (16 * 8.75^2)   = 1 / 1225 -> -30.88 dB
%      Integrating S_cont(f) over (-inf, inf) yields Eb/Tb = 1 (half of total power).
%
%   2) Discrete Spectral Lines: The periodic mean waveform on [0, Tb) is
%      p_mean(t) = 0.5*A*(exp(-j*pi*t/Tb) + exp(+j*pi*t/Tb)) = A*cos(pi*t/Tb).
%      Its Fourier series coefficients at f = k/Tb are:
%        c_k = (1/Tb) * int_0^Tb A*cos(pi*t/Tb)*exp(-j*2*pi*k*t/Tb) dt
%            = (A / (2*Tb)) * [ (exp(j*pi*(1-2k)) - 1)/(j*pi*(1-2k)/Tb) ...
%                             + (exp(-j*pi*(1+2k)) - 1)/(-j*pi*(1+2k)/Tb) ]
%            = (A / (2*pi)) * [ -2/(j*(1-2k)) - 2/(-j*(1+2k)) ]
%            = (j * A / pi) * [ 1/(1-2k) - 1/(1+2k) ]
%            = (j * 4 * A * k) / (pi * (1 - 4*k^2))
%      For k = 0, c_0 = 0 (no DC line). Summing the line powers across all k != 0:
%        sum_{k != 0} |c_k|^2 = 2 * sum_{k=1}^inf (16 * A^2 * k^2) / (pi^2 * (4*k^2 - 1)^2)
%                             = (32 * A^2 / pi^2) * (pi^2 / 64) = A^2 / 2 = Eb / Tb = 1.0 W,
%      confirming that the discrete spectral lines carry half the total power (1.0 W)
%      while the continuous spectrum carries the other half (1.0 W).
% =========================================================================

% =========================================================================
% Why W.' Transpose is Essential in reshape(W.', 1, []):
%   W is an (Nbits x Ns) matrix where row m holds the Ns time samples of bit m.
%   MATLAB stores matrices in column-major order, so reshape(W, 1, []) without
%   transpose would interleave sample 1 of all bits, then sample 2 of all bits,
%   etc. Transposing to W.' (Ns x Nbits) places each bit's Ns samples in a
%   single column, so reshape(W.', 1, []) concatenates bit 1, bit 2, ... in time.
% =========================================================================

% =========================================================================
% Predictions Before Running (Midpoint Sampling t = ((0:Ns-1) + 0.5)*dt):
% 1) Main lobe centres: f*Tb = -0.5 and f*Tb = +0.5 (merged into one broad
%    central lobe peaking at u = 0 because the two coherent pulses interfere).
% 2) Spectral nulls: Nulls of cos^2(pi*u) occur at half-integers u = ±0.5, ±1.5,
%    ±2.5, ... except u = ±0.5 where (u^2 - 0.25)^2 also vanishes (l'Hopital
%    limit gives non-zero value 1/4 there), so the first true nulls sit at u = ±1.5, ±2.5, ±3.5, ...
% 3) Sidelobe decay rate: S_cont(u) decays as 1 / u^4 -> -12.04 dB per octave
%    (~12 dB/octave, or 40 dB/decade), twice as steep as a single rectangular pulse
%    because p_diff(t) = -j*A*sin(pi*t/Tb) is continuous (zero) at t = 0 and t = Tb!
% 4) Discrete spectral lines & DC artifact fix: Discrete lines appear at non-zero
%    integers u = ±1, ±2, ±3, ...; with midpoint sampling t = ((0:Ns-1) + 0.5)*dt,
%    sum(cos(pi*t/Tb)) = 0 identically, so the spurious DC spike at u = 0 disappears!
% =========================================================================

% Quick 3-bit, Ns = 4 verification of reshape(W.', 1, []) vs reshape(W, 1, [])
demo_S = [1 2 3 4; 5 6 7 8];
demo_bits = [0 1 0];
demo_W = demo_S(demo_bits + 1, :);
fprintf('3-bit (Ns=4) reshape WITH transpose:    %s\n', num2str(reshape(demo_W.', 1, [])));
fprintf('3-bit (Ns=4) reshape WITHOUT transpose: %s\n\n', num2str(reshape(demo_W, 1, [])));

% Simulation parameters
Tb = 1;
Eb = 1;
Ns = 16;
fs = Ns / Tb;
dt = 1 / fs;
t = ((0:Ns-1) + 0.5) * dt;   % Midpoint sampling eliminates the DC artifact at u = 0

A = sqrt(2 * Eb / Tb);
df = 1 / Tb;
s1_tilde = A * exp(-1j * pi * df * t);
s2_tilde = A * exp(+1j * pi * df * t);
S = [s1_tilde; s2_tilde];

bitsPerSeg = 2048;
L = bitsPerSeg * Ns;
f = (-L/2 : L/2 - 1) * (fs / L);
u = f * Tb;

segCounts = [20, 250];
P_runs = zeros(length(segCounts), L);

for r = 1:length(segCounts)
    numSegs = segCounts(r);
    Nbits = numSegs * bitsPerSeg;
    
    bits = randi([0 1], 1, Nbits);
    W = S(bits + 1, :);
    x = reshape(W.', 1, []);
    
    X = reshape(x, L, []);
    P_seg = abs(fft(X)).^2 / (L * fs);
    P_avg = fftshift(mean(P_seg, 2)).';
    P_runs(r, :) = P_avg;
    
    fprintf('Segments = %3d | Integrated total PSD power = %.4f (expected 2*Eb/Tb = %.4f)\n', ...
            numSegs, trapz(f, P_avg), 2 * Eb / Tb);
end

% Coherent continuous PSD theory: S_cont(u) = (Eb/2)*cos^2(pi*u) / (pi^2*(u^2 - 0.25)^2)
% Handle removable 0/0 singularities at u = ±0.5 cleanly:
S_cont = zeros(size(u));
singMask = abs(abs(u) - 0.5) < 1e-12;
S_cont(~singMask) = (Eb / 2) * (cos(pi * u(~singMask)).^2) ./ ...
                    (pi^2 * (u(~singMask).^2 - 0.25).^2);
S_cont(singMask) = Eb / 2;   % Exact limit as u -> ±0.5: (Eb/2)*(pi^2)/(pi^2 * 1) = Eb/2

P_cont_int = trapz(f, S_cont);
S0_peak = 8 * Eb / pi^2;
fprintf('Integrated continuous PSD = %.4f (expected Eb/Tb = %.4f)\n', P_cont_int, Eb / Tb);

% Read sidelobe levels directly off the plotted S_cont array at u = 0, 1, 2, 3
idx0 = find(u == 0);
idx1 = find(u == 1);
idx2 = find(u == 2);
idx3 = find(u == 3);
fprintf('Continuous PSD relative levels (from S_cont array) -> u=±1: %.2f dB | u=±2: %.2f dB | u=±3: %.2f dB\n', ...
        10*log10(S_cont(idx1) / S_cont(idx0)), ...
        10*log10(S_cont(idx2) / S_cont(idx0)), ...
        10*log10(S_cont(idx3) / S_cont(idx0)));

% Normalize dB plots to continuous peak S_cont(0) = 8*Eb/pi^2 so levels read directly
P_20_dB   = 10 * log10(P_runs(1, :) / S0_peak);
P_250_dB  = 10 * log10(P_runs(2, :) / S0_peak);
S_cont_dB = 10 * log10(S_cont / S0_peak);

figure(1);
plot(u, P_20_dB, 'Color', [0.72 0.72 0.72], 'LineWidth', 0.8); hold on;
plot(u, P_250_dB, 'b-', 'LineWidth', 1.2);
plot(u, S_cont_dB, 'r--', 'LineWidth', 1.5);
grid on;
xlim([-4 4]);
ylim([-50 10]);
xlabel('Normalized Frequency (f \cdot T_b)');
ylabel('PSD Relative to Continuous Peak (dB)');
title('BFSK Baseband Equivalent PSD (\Deltaf = 1/T_b): Midpoint Sampling & Coherent Theory');
legend('20 Segments', '250 Segments', 'Coherent Continuous PSD (Theory)', ...
       'Location', 'northeast');

toc

% =========================================================================
% Report Comment (3-4 sentences):
%   The occupied bandwidth of BFSK is set by both the frequency separation
%   Delta_f = 1/Tb (placing the two tones at f*Tb = ±0.5) and the bit rate 1/Tb
%   (which puts the first spectral nulls at f*Tb = ±1.5). Because the baseband
%   waveform jumps discontinuously from -A to +A at bit boundaries whenever
%   the transmitted bit changes, its periodic mean A*cos(pi*t/Tb) has jump
%   discontinuities at t = 0 and t = Tb that generate strong discrete spectral
%   lines at all non-zero integers f*Tb = ±1, ±2, ... (decaying at only 6 dB/octave),
%   while the continuous difference pulse -j*A*sin(pi*t/Tb) is continuous at the
%   boundaries and decays faster at 12 dB/octave. Eliminating those boundary
%   phase jumps via continuous-phase FSK (CPFSK/MSK) suppresses both the discrete
%   lines and high sidelobes.
% =========================================================================