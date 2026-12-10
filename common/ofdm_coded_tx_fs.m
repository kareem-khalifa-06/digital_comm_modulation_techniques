function [X, interlBits] = ofdm_coded_tx_fs(dataBits, scheme, EbInfo, N, R, C)
% OFDM_CODED_TX_FS Frequency-domain coded + interleaved OFDM symbol mapper
%                  for frequency-selective fading (T3.9).
%   [X, interlBits] = ofdm_coded_tx_fs(dataBits, scheme, EbInfo, N, R, C)

Ebc = EbInfo / 5;
codedBits = rep_encode(dataBits, 'blockwise', scheme);
interlBits = interleave(codedBits, R, C);
symbols = map_bits(interlBits, scheme, Ebc);
X = reshape(symbols, N, []);
end