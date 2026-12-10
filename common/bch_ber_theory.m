function [ber_approx, pw_approx] = bch_ber_theory(p_vec, n, t)
% BCH_BER_THEORY Bounded-distance hard-decision BER and word error probability
%                for an (n, k, t) binary BCH code given raw coded-bit BER p.
%   [ber_approx, pw_approx] = bch_ber_theory(p_vec, n, t)
%
%   Formulas (ignoring rare miscorrections beyond t errors):
%       Pw  ≈ sum_{j = t+1}^{n} nchoosek(n, j) * p^j * (1 - p)^(n - j)
%       BER ≈ (1/n) * sum_{j = t+1}^{n} j * nchoosek(n, j) * p^j * (1 - p)^(n - j)
%   Computed in log-space via gammaln to prevent binomial overflow at n = 255.
%
%   Inputs:
%       p_vec - Vector of raw coded-bit crossover probabilities p in [0, 0.5]
%       n     - Block length (default 255)
%       t     - Error-correction capability (default 18)
%   Outputs:
%       ber_approx - Approximate post-decoding bit error rate
%       pw_approx  - Approximate codeword (block) error probability

if nargin < 2 || isempty(n), n = 255; end
if nargin < 3 || isempty(t), t = 18;  end

p_row = p_vec(:).';
ber_approx = zeros(size(p_row));
pw_approx  = zeros(size(p_row));

j = ((t + 1):n).';   % Column vector of uncorrectable error weights
log_binom = gammaln(n + 1) - gammaln(j + 1) - gammaln(n - j + 1);

for idx = 1:length(p_row)
    p = p_row(idx);
    if p <= 0
        pw_approx(idx)  = 0;
        ber_approx(idx) = 0;
    elseif p >= 1
        pw_approx(idx)  = 1;
        ber_approx(idx) = 1;
    else
        log_terms = log_binom + j .* log(p) + (n - j) .* log1p(-p);
        terms = exp(log_terms);
        pw_approx(idx)  = sum(terms);
        ber_approx(idx) = sum((j / n) .* terms);
    end
end
end