function [ber_flat_soft, ber_flat_hard, ber_fs_hard, ber_fs_soft] = p3_theory_coded(EbNo_dB_vec, scheme)
% P3_THEORY_CODED Evaluates theoretical BER curves for rate-1/5 repetition
%                 over flat and frequency-selective Rayleigh OFDM channels.
%   [ber_flat_soft, ber_flat_hard, ber_fs_hard, ber_fs_soft] = p3_theory_coded(EbNo_dB_vec, scheme)
%
%   Can also be executed directly with no arguments (clicking Run in MATLAB)
%   to print the BPSK theoretical BER table over 0:2:16 dB.
%
%   Note on 16-QAM:
%       Uses the exact 3-term Gray-coded 16-QAM conditional BER
%       p(x) = (3/4)*Q(u) + (1/2)*Q(3u) - (1/4)*Q(5u) with u = sqrt(0.8*x*gc),
%       which properly saturates at 0.5 as x -> 0 (unlike the 1-term high-SNR
%       approximation which saturates at 0.375). For FS hard majority, B(p_bar)
%       treats all 5 copies as having equal average raw BER p_bar.

addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));

if nargin < 1 || isempty(EbNo_dB_vec)
    EbNo_dB_vec = 0:2:16;
end
if nargin < 2 || isempty(scheme)
    scheme = 'bpsk';
end

B = @(p) 10 * (p.^3) .* ((1 - p).^2) + 5 * (p.^4) .* (1 - p) + (p.^5);
assert(abs(B(0.5) - 0.5) < 1e-15, 'Majority function B(0.5) check failed!');

numPts = length(EbNo_dB_vec);
ber_flat_soft = zeros(1, numPts);
ber_flat_hard = zeros(1, numPts);
ber_fs_hard   = zeros(1, numPts);
ber_fs_soft   = zeros(1, numPts);

for idx = 1:numPts
    g  = 10^(EbNo_dB_vec(idx) / 10);
    gc = g / 5;
    
    switch lower(char(scheme))
        case 'bpsk'
            ber_flat_soft(idx) = 0.5 * (1 - sqrt(g / (1 + g)));
            ber_flat_hard(idx) = integral(@(x) B(q_func(sqrt(2 * x * gc))) .* exp(-x), 0, Inf);
            
            p_bar = 0.5 * (1 - sqrt(gc / (1 + gc)));
            ber_fs_hard(idx) = B(p_bar);
            
            ber_fs_soft(idx) = integral(@(x) q_func(sqrt(2 * x * gc)) .* (x.^4) .* exp(-x) / 24, 0, Inf);
            
        case 'qam16'
            ber_flat_soft(idx) = NaN;
            
            % Exact 3-term Gray 16-QAM conditional BER (reaches 0.5 at x = 0)
            p16_cond = @(x) 0.75 * q_func(sqrt(0.8 * x * gc)) ...
                          + 0.50 * q_func(3 * sqrt(0.8 * x * gc)) ...
                          - 0.25 * q_func(5 * sqrt(0.8 * x * gc));
            ber_flat_hard(idx) = integral(@(x) B(p16_cond(x)) .* exp(-x), 0, Inf);
            
            % Exact 3-term Rayleigh-averaged per-copy BER for FS hard majority
            p_bar_16 = 0.5 * ( 0.75 * (1 - sqrt((0.4 * gc) / (1 + 0.4 * gc))) ...
                             + 0.50 * (1 - sqrt((3.6 * gc) / (1 + 3.6 * gc))) ...
                             - 0.25 * (1 - sqrt((10.0 * gc) / (1 + 10.0 * gc))) );
            ber_fs_hard(idx) = B(p_bar_16);
            ber_fs_soft(idx) = NaN;
            
        otherwise
            error('Unsupported scheme: %s', char(scheme));
    end
end

if nargout == 0
    fprintf('=== %s Rate-1/5 Repetition Theory ===\n', upper(char(scheme)));
    fprintf('Eb/N0 | Flat Soft   | Flat Hard   | FS Hard     | FS Soft MRC\n');
    fprintf('--------------------------------------------------------------\n');
    for k = 1:numPts
        fprintf(' %4.1f | %.4e  | %.4e  | %.4e  | %.4e\n', ...
                EbNo_dB_vec(k), ber_flat_soft(k), ber_flat_hard(k), ber_fs_hard(k), ber_fs_soft(k));
    end
end
end