clc; clear; close all;
addpath('../common');
rng(1);

% =========================================================================
% Predictions before running (Eb = 1.5, N = 1.2e6 bits, multiple of 12):
% 1) Maximum absolute difference between map_bits(...) and the specific
%    mapper called with Es = k * Eb:
%    Exactly 0 for all four schemes, because map_bits computes Es = k * Eb
%    and delegates directly to the underlying specific mapper with identical
%    floating-point arithmetic.
% 2) Whether demap_symbols(y, scheme, Eb) on a noisy y gives bits identical
%    to the specific demapper:
%    Yes (isequal == true / 1) for all four schemes, because both receive the
%    exact same noisy symbol vector y and apply identical decision boundaries
%    (and identical Es = 4 * Eb for 16-QAM).
% =========================================================================

Eb = 1.5;
N = 1.2e6; % Multiple of 12 (divisible by 1, 2, 3, and 4)
EbNo_dB = 6;
schemes = {'bpsk', 'qpsk', 'psk8', 'qam16'};

fprintf('Scheme |  k  | Expected Es | Mean(|x|^2) | Max Map Diff | Demap Equal\n');
fprintf('------------------------------------------------------------------------\n');

for idx = 1:length(schemes)
    scheme = schemes{idx};
    k = bits_per_symbol(scheme);
    Es = k * Eb;
    bits = randi([0 1], 1, N);

    % Generic vs. specific mapper
    x_gen = map_bits(bits, scheme, Eb);
    switch scheme
        case 'bpsk'
            x_spec = bpsk_mapper(bits, Eb);
        case 'qpsk'
            x_spec = qpsk_mapper(bits, Es);
        case 'psk8'
            x_spec = psk8_mapper(bits, Es);
        case 'qam16'
            x_spec = qam16_mapper(bits, Es);
    end

    maxMapDiff = max(abs(x_gen - x_spec));
    meanEnergy = mean(abs(x_gen).^2);

    % Noisy channel test: generic vs. specific demapper
    y = add_awgn(x_gen, Eb, EbNo_dB);
    rx_gen = demap_symbols(y, scheme, Eb);
    switch scheme
        case 'bpsk'
            rx_spec = bpsk_demapper(y);
        case 'qpsk'
            rx_spec = qpsk_demapper(y);
        case 'psk8'
            rx_spec = psk8_demapper(y);
        case 'qam16'
            rx_spec = qam16_demapper(y, Es);
    end

    demapEqual = isequal(rx_gen, rx_spec);

    fprintf('%-6s |  %d  |   %7.4f   |   %7.4f   |   %.2e   |      %d\n', ...
        scheme, k, Es, meanEnergy, maxMapDiff, demapEqual);

    assert(maxMapDiff == 0, 'Mapper mismatch for %s', scheme);
    assert(demapEqual, 'Demapper mismatch for %s', scheme);
end

% Verify unknown scheme triggers custom error
fprintf('\nTesting unknown scheme error handling...\n');
try
    bits_per_symbol('qam64');
    error('Expected an error for unknown scheme, but none was thrown!');
catch ME
    fprintf('Caught expected error: %s\n', ME.message);
end

% Verify qam16_demapper without Es triggers required-argument error
fprintf('Testing qam16_demapper missing Es error handling...\n');
try
    qam16_demapper(1 + 1j);
    error('Expected an error when Es is omitted, but none was thrown!');
catch ME
    fprintf('Caught expected error: %s\n', ME.message);
end