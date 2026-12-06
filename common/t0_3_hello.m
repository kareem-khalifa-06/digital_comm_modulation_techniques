clc; clear; close all;
x = 0:2:12;
y1 = 10.^(-x/2);
y2 = 10.^(-x/4);
% y1 @ x = 12 is expected to be 1e-06

% Shape prediction: On a semilogy plot, both y1 and y2 will appear as straight
% lines with negative slopes (-1/2 and -1/4 decades per dB). Taking log10 of
% y = 10^(-x/k) yields log10(y) = -(1/k)*x, which is a linear function of x.

figure(1)
plot(x, y1, 'o-');
xlabel("Eb/No (dB)");
ylabel("BER");
title("BER vs. Eb/No on Linear Scale");

figure(2)
semilogy(x, y1, 'o-');
hold on
semilogy(x, y2, 'o-');
xlabel("Eb/No (dB)");
ylabel("BER");
grid on
title("BER vs. Eb/No Comparison (Semilog Scale)");
legend("y1 = 10^{-x/2}", "y2 = 10^{-x/4}", "Location", "southwest");

