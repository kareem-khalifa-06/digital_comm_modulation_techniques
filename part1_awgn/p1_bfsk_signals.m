clc; clear; close all;

% =========================================================================
% Paper Derivations Summary (BFSK Passband & Complex Baseband):
% 1) Orthonormal basis on [0, Tb]:
%      phi_1(t) = sqrt(2/Tb)*cos(2*pi*f1*t), phi_2(t) = sqrt(2/Tb)*cos(2*pi*f2*t)
%      <phi_i, phi_i> = 1 (for fi*Tb >> 1), and <phi_1, phi_2> = 0 when
%      Delta_f = |f2 - f1| = m / (2*Tb) for integer m >= 1.
% 2) Center carrier fc = (f1 + f2)/2 and baseband equivalents:
%      s1_tilde(t) = sqrt(2*Eb/Tb) * exp(-j*pi*Delta_f*t)
%      s2_tilde(t) = sqrt(2*Eb/Tb) * exp(+j*pi*Delta_f*t)
% 3) Passband vs. Baseband inner product & energy (factor of 2):
%      <x, y>_pass = (1/2) * Re{ <x_tilde, y_tilde>_base }
%      E_base = int_0^Tb |s_tilde(t)|^2 dt = 2 * Eb = 2 * E_pass
% =========================================================================

% =========================================================================
% Predictions Before Running (Eb = 1, Tb = 1, Ns = 1000 samples/symbol):
% 1) Baseband energies E_base1 and E_base2:
%    |s_tilde(t)|^2 = 2*Eb/Tb = 2 everywhere on [0, Tb], so integrating over
%    Tb = 1 yields E_base1 = 2.0000 and E_base2 = 2.0000 (= 2*Eb) for ALL
%    frequency spacings Delta_f.
% 2) Passband Gram matrix G (where G(i,j) = (1/2)*Re{<s_tilde_i, s_tilde_j>}):
%    Diagonal entries G(1,1) = G(2,2) = Eb = 1.0000 for all Delta_f.
%    Off-diagonal normalized correlation rho = Re{<s_tilde_1, s_tilde_2>} / (2*Eb)
%    = sinc(2 * Delta_f * Tb) = sin(2*pi*Delta_f*Tb) / (2*pi*Delta_f*Tb):
%      - At Delta_f = 0.25 / Tb: rho = sin(pi/2) / (pi/2) = 2/pi ≈ +0.6366 (non-orthogonal!)
%      - At Delta_f = 0.50 / Tb: rho = sin(pi)   / pi     =  0.0000 (minimum orthogonal spacing!)
%      - At Delta_f = 1.00 / Tb: rho = sin(2*pi) / (2*pi) =  0.0000 (orthogonal!)
% =========================================================================

Eb = 1;
Tb = 1;
Ns = 1000;
dt = Tb / Ns;
t = (0:Ns-1) * dt;   % Left-endpoint Riemann grid on [0, Tb)

spacings_norm = [0.25, 0.5, 1.0];   % Delta_f * Tb

for idx = 1:length(spacings_norm)
    df = spacings_norm(idx) / Tb;

    % Complex baseband waveforms
    s1_tilde = sqrt(2 * Eb / Tb) * exp(-1j * pi * df * t);
    s2_tilde = sqrt(2 * Eb / Tb) * exp(+1j * pi * df * t);

    % Baseband energies: int_0^Tb |s_tilde(t)|^2 dt
    E_base1 = sum(abs(s1_tilde).^2) * dt;
    E_base2 = sum(abs(s2_tilde).^2) * dt;

    % Passband inner-product Gram matrix G(i,j) = (1/2)*Re{<s_tilde_i, s_tilde_j>}
    S = [s1_tilde; s2_tilde];
    G_base = (S * S') * dt;          % Baseband inner product matrix <s_i, s_j>_base
    G = 0.5 * real(G_base);          % Equivalent passband Gram matrix

    rho = G(1, 2) / sqrt(G(1, 1) * G(2, 2));

    fprintf('=== Delta_f = %.2f / Tb ===\n', spacings_norm(idx));
    fprintf('Baseband Energies: E_base1 = %.4f, E_base2 = %.4f (expected 2*Eb = %.1f)\n', ...
        E_base1, E_base2, 2 * Eb);
    fprintf('Passband Gram Matrix G:\n');
    fprintf('   [ %7.4f   %7.4f ]\n', G(1, 1), G(1, 2));
    fprintf('   [ %7.4f   %7.4f ]\n', G(2, 1), G(2, 2));
    fprintf('Normalized correlation rho = %.4f\n\n', rho);
end

% Plot real and imaginary parts of baseband signals for Delta_f = 0.5 / Tb
df_orth = 0.5 / Tb;
s1_orth = sqrt(2 * Eb / Tb) * exp(-1j * pi * df_orth * t);
s2_orth = sqrt(2 * Eb / Tb) * exp(+1j * pi * df_orth * t);

figure(1);
subplot(2, 1, 1);
plot(t / Tb, real(s1_orth), 'b-', 'LineWidth', 1.5); hold on;
plot(t / Tb, real(s2_orth), 'r--', 'LineWidth', 1.5);
grid on;
ylabel('Real Part (I)');
title('BFSK Complex Baseband Signals at Orthogonal Spacing \Deltaf = 0.5 / T_b');
legend('Re\{s_1(t)\}', 'Re\{s_2(t)\}', 'Location', 'northeast');

subplot(2, 1, 2);
plot(t / Tb, imag(s1_orth), 'b-', 'LineWidth', 1.5); hold on;
plot(t / Tb, imag(s2_orth), 'r--', 'LineWidth', 1.5);
grid on;
xlabel('Normalized Time (t / T_b)');
ylabel('Imaginary Part (Q)');
legend('Im\{s_1(t)\}', 'Im\{s_2(t)\}', 'Location', 'northeast');