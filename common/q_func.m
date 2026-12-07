function q = q_func(x)
% Q_FUNC Computes the Gaussian Q-function Q(x) = 0.5 * erfc(x / sqrt(2)).
q = 0.5 * erfc(x / sqrt(2));
end