clc; clear; close all;
z=3+4j;
real(z)
imag(z)
angle(z)
angle(z)*(180/pi)
conj(z)
% z*conj(z) = real(z)^2 + imag(z)^2  equals abs(z)^2
conj(z)*z
abs(z)
N=1e6;
w=randn(1,N);
% mean = 0 var =1
mean(w)
var(w)
nI=sqrt(0.5)*randn(1,N);
mean(nI)
var(nI)
nQ=sqrt(0.5)*randn(1,N);
mean(nQ)
n=nI+nQ*j;
mean(abs(n).^2)




