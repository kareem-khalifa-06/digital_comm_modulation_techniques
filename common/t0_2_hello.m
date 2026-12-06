clc; clear; close all; rng(1);
N=1e6;
b = randi([0 1],1,N);
%disp(b);
%fprintf("Number of Ones %d \n" ,sum(b));
fprintf("Fraction of Ones %.4f \n" ,mean(b));
fprintf('Length = %d\n', length(b));
disp(b(1));
disp(b(end));
disp(b(3:6));
c = 1-b;
%disp(c);
% b is c inverted so number of matches should equal zero
fprintf("Number of matches between b & c is %d \n",sum(c==b));
