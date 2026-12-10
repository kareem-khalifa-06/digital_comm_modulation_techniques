function [ber_exact, ber_approx, pw_exact] = hamming_ber_theory(EbNo_dB_vec, n, k, decodeFn)
% HAMMING_BER_THEORY Exact hard-decision BPSK BER over AWGN for linear block
%                    codes via exhaustive error-pattern enumeration.
%   [ber_exact, ber_approx, pw_exact] = hamming_ber_theory(EbNo_dB_vec, n, k, decodeFn)
%
%   Method:
%       Because the code is linear and syndrome decoding is shift-invariant,
%       error performance depends only on the noise error pattern e in {0,1}^n
%       applied to the all-zero codeword. Enumerating all 2^n patterns e of
%       Hamming weight w = sum(e) and decoding each pattern yields the exact
%       number of decoded message-bit errors m_err(e) in 0..k. Weighting by
%       p^w * (1 - p)^(n - w), where p = Q(sqrt(2 * (k/n) * gamma)), gives the
%       exact bit error probability for every Eb/N0.
%
%   Inputs:
%       EbNo_dB_vec - Row/column vector of information-bit Eb/N0 values in dB
%       n           - Codeword length (e.g., 7 or 15; default 7)
%       k           - Message length (e.g., 4 or 11; default 4)
%       decodeFn    - Optional function handle taking (N x n) -> (N x k)
%                     (defaults to @hamming74_decode for (7,4))
%   Outputs:
%       ber_exact   - Exact decoded message-bit error probability
%       ber_approx  - Leading-order high-SNR approximation c2 * p^2
%       pw_exact    - Exact codeword (block) error probability

if nargin < 2 || isempty(n), n = 7; end
if nargin < 3 || isempty(k), k = 4; end
if nargin < 4 || isempty(decodeFn)
    if n == 7 && k == 4
        decodeFn = @hamming74_decode;
    else
        error('Please provide decodeFn for (%d,%d) code', n, k);
    end
end

% Enumerate all 2^n binary error patterns (2^n x n)
numPatterns = 2^n;
E_all = dec2bin(0:(numPatterns - 1)) - '0';
weights = sum(E_all, 2);                   % (2^n x 1) Hamming weights

% Decode all error patterns assuming all-zero transmitted codeword
M_err_mat = decodeFn(E_all);               % (2^n x k)
msgErrCounts = sum(M_err_mat, 2);          % (2^n x 1) message bit errors in 0..k

% Aggregate total message-bit errors by Hamming weight w = 0..n
% A_msg(w + 1) = sum of message-bit errors across all nchoosek(n, w) patterns of weight w
A_msg = zeros(n + 1, 1);
for w = 0:n
    A_msg(w + 1) = sum(msgErrCounts(weights == w));
end

% Leading-order coefficient for weight-2 patterns: c2 = A_msg(3) / k
c2 = A_msg(3) / k;

% Evaluate across EbNo_dB_vec (vectorized)
EbNo_row = EbNo_dB_vec(:).';
gamma = 10.^(EbNo_row / 10);
gamma_c = (k / n) * gamma;                 % Coded-bit SNR = (k/n) * (Eb/N0)
p = q_func(sqrt(2 * gamma_c));             % Raw hard-decision channel BER

w_vec = (0:n).';                           % (n+1 x 1)
% Matrix of p^w * (1 - p)^(n - w): size (n+1) x length(EbNo_dB_vec)
prob_by_w = (p .^ w_vec) .* ((1 - p) .^ (n - w_vec));

ber_exact  = (A_msg.' * prob_by_w) / k;
ber_approx = c2 * (p .^ 2);

% Exact word error probability (for single-error-correcting perfect Hamming code)
pw_exact = 1 - (1 - p).^n - n .* p .* ((1 - p).^(n - 1));
end