function [bits] = psk8_demapper(symbols)
% PSK8_DEMAPPER Hard-decision Gray-coded 8-PSK demapper.
%   Uses only the received phase angle; Es is not required.
%   Lookup array `k2bits(k + 1, :)` maps sector index k (0..7) to [b0 b1 b2].

theta = mod(angle(symbols), 2 * pi);
k = mod(round(theta / (pi / 4)), 8);

k2bits = [
    0 0 0;  % k = 0 (  0 deg)
    0 0 1;  % k = 1 ( 45 deg)
    0 1 1;  % k = 2 ( 90 deg)
    0 1 0;  % k = 3 (135 deg)
    1 1 0;  % k = 4 (180 deg)
    1 1 1;  % k = 5 (225 deg)
    1 0 1;  % k = 6 (270 deg)
    1 0 0   % k = 7 (315 deg)
];

decided = k2bits(k + 1, :).';
bits = reshape(decided, 1, []);
end