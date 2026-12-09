clc; clear; close all;
addpath('../common');
rng(1);

% =========================================================================
% Part 3 Design Decisions:
%   1) Cyclic prefix length L = 16 (N/16 = 6.25% overhead). Chosen because the
%      project brief leaves CP length open and L = 16 comfortably exceeds
%      typical short multipath delay spreads.
%   2) SNR x-axis definition in Part 3: Defined as Eb/N0 where Eb is the energy
%      per information bit (matching Part 4 so the 1/5 repetition code pays its
%      rate penalty: coded bit energy = Eb/5). The cyclic prefix is treated as
%      free overhead and not counted in Eb (counting it would shift every curve
%      by 10*log10(272/256) = +0.26 dB).
% =========================================================================

% =========================================================================
% Predictions Before Running (N = 256 subcarriers, M = 100 OFDM symbols):
%
% 1) Basic CP checks with L = 16:
%    - size(add_cp(x, 16)): [272, 100] (since N + L = 256 + 16 = 272).
%    - isequal(cp(1:16, :), x(end-15:end, :)): logical 1 (true).
%    - max(|remove_cp(add_cp(x, 16), 16) - x|): exactly 0.
%    - Mean per-sample power after adding CP: unchanged (~1.0000 for unit-power
%      BPSK), because the CP merely duplicates existing samples without changing
%      their statistical distribution.
%
% 2) Multipath circular-convolution proof with 3-tap channel h = [0.8 0.5 0.3]
%    (channel memory = length(h) - 1 = 2 samples), comparing received Y_rx
%    against H .* X where H = fft(h, N).':
%    - L = 16 (L >= 2): max(|Y_rx - H .* X|) at floating-point precision (~1e-15),
%      including symbol 1 (the 16-sample CP absorbs the 2-sample zero-state transient).
%    - L = 2  (L == 2): max(|Y_rx - H .* X|) at floating-point precision (~1e-15),
%      the exact minimum CP length equal to channel memory (taps - 1 = 2).
%    - L = 1  (L < 2):  max(|Y_rx - H .* X|) breaks down to order ~0.3 - 0.8
%      because tap h(3) = 0.3 spills across the symbol boundary, causing ISI/ICI.
%    - L = 0  (no CP):  max(|Y_rx - H .* X|) breaks down to order ~0.8 - 1.5
%      because both h(2) = 0.5 and h(3) = 0.3 cause severe ISI and ICI.
% =========================================================================

N = 256;
M = 100;
Eb = 1;

bits = randi([0 1], 1, N * M);
symbols = map_bits(bits, 'bpsk', Eb);
X = reshape(symbols, N, M);
x = ofdm_mod(X);

% -------------------------------------------------------------------------
% Step 2: Basic CP Checks (L = 16)
% -------------------------------------------------------------------------
L_default = 16;
x_cp = add_cp(x, L_default);
x_rec = remove_cp(x_cp, L_default);

cp_match = isequal(x_cp(1:L_default, :), x(end - L_default + 1 : end, :));
rec_err  = max(abs(x_rec(:) - x(:)));
pwr_before = mean(abs(x(:)).^2);
pwr_after  = mean(abs(x_cp(:)).^2);

fprintf('=== Basic CP Checks (L = %d, N = %d, M = %d) ===\n', L_default, N, M);
fprintf('  size(add_cp(x, 16))           = [%d, %d] (Expected: [272, 100])\n', size(x_cp, 1), size(x_cp, 2));
fprintf('  CP matches tail (isequal)     = %d (Expected: 1)\n', cp_match);
fprintf('  remove_cp round-trip max err  = %.4e (Expected: 0)\n', rec_err);
fprintf('  Mean power before / after CP  = %.4f / %.4f\n\n', pwr_before, pwr_after);

% -------------------------------------------------------------------------
% Step 3: Multipath Channel Convolution Proof (h = [0.8 0.5 0.3])
% -------------------------------------------------------------------------
h = [0.8, 0.5, 0.3];
H = fft(h, N).';          % (N x 1) frequency response (.' avoids conjugation)
Y_ideal = H .* X;         % Exact frequency-domain flat-per-subcarrier model

L_list = [16, 2, 1, 0];

fprintf('=== 3-Tap Multipath Channel Test: h = [0.8, 0.5, 0.3] (Memory = 2) ===\n');
fprintf('  CP Length L | Max Error |Y_rx - H.*X| | First-Symbol Max Error\n');
fprintf('  ---------------------------------------------------------------\n');

for idx = 1:length(L_list)
    L = L_list(idx);
    
    % Prepend CP and serialize column-by-column into a 1-D transmit stream
    x_tx_mat = add_cp(x, L);
    xs = x_tx_mat(:).';
    
    % Causal linear convolution through multipath channel (starts at zero state)
    ys = filter(h, 1, xs);
    
    % Reshape back into (N + L) x M blocks, strip CP, and FFT demodulate
    y_rx_mat = reshape(ys, N + L, M);
    y_no_cp  = remove_cp(y_rx_mat, L);
    Y_rx     = ofdm_demod(y_no_cp);
    
    maxErrAll  = max(abs(Y_rx(:) - Y_ideal(:)));
    maxErrSym1 = max(abs(Y_rx(:, 1) - Y_ideal(:, 1)));
    
    fprintf('      %2d      |       %.4e       |        %.4e\n', ...
            L, maxErrAll, maxErrSym1);
end

% =========================================================================
% Report Sentence:
%   In our OFDM simulations, we model frequency-flat Rayleigh fading directly
%   in the frequency domain as Y[k] = H[k]X[k] + W[k]; this multipath experiment
%   confirms that whenever the cyclic prefix length L is at least the channel
%   memory (number of taps minus one), linear channel convolution becomes
%   circular convolution and the frequency-domain per-subcarrier model is
%   exact to machine precision.
% =========================================================================