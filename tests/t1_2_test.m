clc; clear; close all;
addpath("../common");

% Case 1: bits = [0 1 1 0] & Eb = 4
% Prediction: s1 = [-2 2 2 -2], b1 = [0 1 1 0]
bits1 = [0 1 1 0];
s1 = bpsk_mapper(bits1, 4)
b1 = bpsk_demapper(s1)

% Case 2: N = 1e6 random bits & Eb = 4
% Prediction: mean(abs(s2).^2) = 4 (equal to Eb), and BER = 0 with no noise
N = 1e6;
bits2 = randi([0 1], 1, N);
s2 = bpsk_mapper(bits2, 4);
mean(abs(s2).^2)

b2 = bpsk_demapper(s2);
[nErr, ber] = count_errors(bits2, b2)