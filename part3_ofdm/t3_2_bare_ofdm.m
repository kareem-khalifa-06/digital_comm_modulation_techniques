clc; clear; close all;
addpath('../common');
rng(1);

% =========================================================================
% Quick 6-element (3 x 2) Reshape Order Verification:
%   Demonstrates that reshape(v, 3, []) fills column 1 with the first 3
%   elements [1; 2; 3] and column 2 with [4; 5; 6], and v(:).' restores
%   [1 2 3 4 5 6] in exact original order.
% =========================================================================
v_demo = 1:6;
M_demo = reshape(v_demo, 3, []);
assert(isequal(M_demo(:, 1), [1; 2; 3]) && isequal(M_demo(:).', v_demo), ...
       'Column-major reshape order check failed!');

% =========================================================================
% Predictions Before Running (N = 256 subcarriers, M = 1000 OFDM symbols, Eb = 1):
%
% 1) Bit counts per OFDM symbol and in total (M = 1000):
%    - BPSK  (k = 1 bit/subcarrier):  256 bits/symbol  -> 256,000 bits total.
%    - 16-QAM (k = 4 bits/subcarrier): 1024 bits/symbol -> 1,024,000 bits total.
%
% 2) Mean time-domain sample power mean(abs(x(:)).^2):
%    Because ofdm_mod applies sqrt(N)*ifft(X, N, 1), average time-domain power
%    equals average frequency-domain symbol energy Es = k * Eb:
%    - BPSK  (Es = 1 * Eb = 1): mean(|x|^2) ≈ 1.0000.
%    - 16-QAM (Es = 4 * Eb = 4): mean(|x|^2) ≈ 4.0000.
%
% 3) Round-trip error max(abs(Y - X)):
%    Floating-point machine precision (~1e-15) for both BPSK and 16-QAM.
%
% 4) Peak-to-Average Power Ratio (PAPR = max(|x|^2) / mean(|x|^2)):
%    Worst-case theoretical peak for N = 256 coherent subcarriers is N = 256
%    (24.08 dB), which happens only if all 256 phases align at one instant.
%    For M = 1000 random OFDM symbols (256,000 complex Gaussian-like time
%    samples), typical measured PAPR sits near ~10-13 (roughly 10-11 dB;
%    closest to the guess of 10 rather than 3 or 100).
% =========================================================================

N = 256;          % Number of subcarriers per OFDM symbol
M = 1000;         % Number of OFDM symbols
Eb = 1;

schemes = {'bpsk', 'qam16'};

for s = 1:length(schemes)
    scheme = schemes{s};
    k = bits_per_symbol(scheme);
    
    bitsPerSym = N * k;
    totalBits  = bitsPerSym * M;
    
    % Generate bits, map to QAM/PSK symbols, arrange into N x M matrix
    bits = randi([0 1], 1, totalBits);
    symbols = map_bits(bits, scheme, Eb);
    X = reshape(symbols, N, M);
    
    % OFDM modulation & noiseless demodulation
    x = ofdm_mod(X);
    Y = ofdm_demod(x);
    
    % Flatten column-by-column back to a row and demap
    rxSymbols = Y(:).';
    rxBits = demap_symbols(rxSymbols, scheme, Eb);
    
    [nErr, ber] = count_errors(bits, rxBits);
    meanPwr = mean(abs(x(:)).^2);
    peakPwr = max(abs(x(:)).^2);
    papr    = peakPwr / meanPwr;
    rtErr   = max(abs(Y(:) - X(:)));
    
    fprintf('=== %s (k = %d) ===\n', upper(scheme), k);
    fprintf('  Bits/symbol = %4d | Total bits = %7d\n', bitsPerSym, totalBits);
    fprintf('  mean(|x|^2) = %.4f (Expected Es = %.1f)\n', meanPwr, k * Eb);
    fprintf('  Round-trip max(|Y - X|) = %.4e\n', rtErr);
    fprintf('  Noiseless nErr = %d | BER = %.4e\n', nErr, ber);
    fprintf('  Measured PAPR = %.2f (%.2f dB)\n\n', papr, 10*log10(papr));
end