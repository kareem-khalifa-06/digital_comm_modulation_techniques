clc; clear; close all;
addpath('common');

% --- Case 1: Identical vectors (N = 100) ---
% Prediction: nErr = 0, ber = 0
tx1 = randi([0 1], 1, 100);
rx1 = tx1;
[nErr1, ber1] = count_errors(tx1, rx1)

% --- Case 2: Fully inverted vectors (N = 100) ---
% Prediction: nErr = 100, ber = 1
tx2 = randi([0 1], 1, 100);
rx2 = 1 - tx2;
[nErr2, ber2] = count_errors(tx2, rx2)

% --- Case 3: Two independent random vectors (N = 1e6) ---
% Prediction: nErr ≈ 500,000, ber ≈ 0.5 (since each bit matches with probability 0.5)
N = 1e6;
tx3 = randi([0 1], 1, N);
rx3 = randi([0 1], 1, N);
[nErr3, ber3] = count_errors(tx3, rx3)

% --- Case 4: 100 bits with positions 5, 20, and 77 flipped ---
% Prediction: nErr = 3, ber = 0.03
tx4 = randi([0 1], 1, 100);
rx4 = tx4;
rx4([5 20 77]) = 1 - rx4([5 20 77]);
[nErr4, ber4] = count_errors(tx4, rx4)

% --- Case 5: Call with different lengths ---
% Prediction: Execution stops and throws an error with message 'Length mismatch'
tx5 = randi([0 1], 1, 100);
rx5 = randi([0 1], 1, 99);
[nErr5, ber5] = count_errors(tx5, rx5)