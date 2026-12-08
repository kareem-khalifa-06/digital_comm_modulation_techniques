clc; clear; close all;
addpath('../common');

% Generate all 8 constellation points by passing each sector's bit triple
% through psk8_mapper and verifying angle, round-trip demapping, and Gray distance.
k2bits = [
    0 0 0;
    0 0 1;
    0 1 1;
    0 1 0;
    1 1 0;
    1 1 1;
    1 0 1;
    1 0 0
];

Es = 3;
allBits = reshape(k2bits.', 1, []);
syms = psk8_mapper(allBits, Es);
rxBits = psk8_demapper(syms);

assert(isequal(allBits, rxBits), 'Round-trip mapper/demapper mismatch!');

fprintf('k | Angle (deg) | Bits | Hamming Dist to Next (k -> k+1 mod 8)\n');
fprintf('-----------------------------------------------------------------\n');

for k = 0:7
    idx1 = k + 1;
    idx2 = mod(k + 1, 8) + 1;
    
    deg = mod(rad2deg(angle(syms(idx1))), 360);
    hammingDist = sum(k2bits(idx1, :) ~= k2bits(idx2, :));
    
    fprintf('%d |    %5.1f    | %d%d%d  |                 %d\n', ...
            k, deg, k2bits(idx1, 1), k2bits(idx1, 2), k2bits(idx1, 3), hammingDist);
end
