function [out1, out2] = bch255131_codec(mode, inData)
% BCH255131_CODEC Base-MATLAB binary BCH(255,131,t=18) systematic encoder
%                 and Berlekamp-Massey + Chien search decoder over GF(2^8).
%   Usage:
%       C = bch255131_codec('encode', M)
%           M: (N x 131) binary message matrix -> C: (N x 255) systematic codewords
%       [M_hat, cnumerr] = bch255131_codec('decode', R)
%           R: (N x 255) binary received matrix -> M_hat: (N x 131) decoded messages,
%           cnumerr: (N x 1) corrected error count (0..18) or -1 on failure.
%
%   Note: Communications Toolbox (bchenc/bchdec) is not installed in this MATLAB
%   Online session, so this function implements exact GF(2^8) arithmetic using
%   primitive polynomial p(x) = x^8 + x^4 + x^3 + x^2 + 1 (0x11D).

persistent gf_exp gf_log g_poly H_synd chien_eval G_sys

if isempty(gf_exp)
    % 1) Build GF(2^8) exp/log tables with primitive polynomial 0x11D (285)
    prim = 285;
    gf_exp = zeros(1, 510);
    gf_log = zeros(1, 256);
    x = 1;
    for i = 0:254
        gf_exp(i + 1) = x;
        gf_log(x + 1) = i;
        x = bitshift(x, 1);
        if x >= 256
            x = bitxor(x, prim);
        end
    end
    gf_exp(256:510) = gf_exp(1:255);
    
    % 2) Generator polynomial g(x) = LCM of minimal polynomials of alpha^1..alpha^36
    %    Degree = n - k = 255 - 131 = 124 (gives t = 18, designed distance 37)
    visited = false(1, 256);
    g_poly = 1;
    for i = 1:36
        if ~visited(i + 1)
            coset = [];
            cur = i;
            while ~visited(cur + 1)
                visited(cur + 1) = true;
                coset(end + 1) = cur; %#ok<AGROW>
                cur = mod(2 * cur, 255);
            end
            mp = 1;
            for c = coset
                root = gf_exp(c + 1);
                mp_next = zeros(1, length(mp) + 1);
                mp_next(1:end-1) = mp;
                for k = 1:length(mp)
                    if mp(k) ~= 0
                        prod_val = gf_exp(gf_log(mp(k) + 1) + gf_log(root + 1) + 1);
                        mp_next(k + 1) = bitxor(mp_next(k + 1), prod_val);
                    end
                end
                mp = mp_next;
            end
            g_poly = mod(conv(g_poly, mp), 2);
        end
    end
    assert(length(g_poly) == 125, 'BCH(255,131) generator degree must be 124!');
    
    % 3) Precompute systematic generator matrix G_sys (131 x 255)
    G_sys = zeros(131, 255);
    for r = 1:131
        rem_vec = zeros(1, 255);
        rem_vec(r) = 1;
        for col = 1:131
            if rem_vec(col) == 1
                rem_vec(col : col + 124) = bitxor(rem_vec(col : col + 124), g_poly);
            end
        end
        G_sys(r, r) = 1;
        G_sys(r, 132:255) = rem_vec(132:255);
    end
    
    % 4) Precompute syndrome evaluation table H_synd (255 x 36)
    powers = (254:-1:0).';
    roots_idx = 1:36;
    exps = mod(powers * roots_idx, 255);
    H_synd = gf_exp(exps + 1);
    
    % 5) Precompute Chien search evaluation matrix for sigma(alpha^(-pos))
    inv_p = mod(255 - powers, 255);
    deg_vec = 0:18;
    chien_exps = mod(inv_p * deg_vec, 255);
    chien_eval = gf_exp(chien_exps + 1);
end

switch lower(char(mode))
    case 'encode'
        M = inData;
        if ~ismatrix(M) || size(M, 2) ~= 131
            error('Input M must be an N-by-131 binary matrix');
        end
        out1 = mod(M * G_sys, 2);
        
    case 'decode'
        R = inData;
        if ~ismatrix(R) || size(R, 2) ~= 255
            error('Input R must be an N-by-255 binary matrix');
        end
        N = size(R, 1);
        M_hat = R(:, 1:131);
        cnumerr = zeros(N, 1);
        
        S = zeros(N, 36);
        for col = 1:255
            nz = find(R(:, col));
            if ~isempty(nz)
                for s_idx = 1:36
                    S(nz, s_idx) = bitxor(S(nz, s_idx), H_synd(col, s_idx));
                end
            end
        end
        
        errWords = find(any(S ~= 0, 2)).';
        for idx = errWords
            s = S(idx, :);
            
            C_poly = [1, zeros(1, 36)];
            B_poly = [1, zeros(1, 36)];
            L = 0;
            m = 1;
            b = 1;
            
            for n_step = 0:35
                d = s(n_step + 1);
                for i = 1:L
                    c_val = C_poly(i + 1);
                    s_val = s(n_step + 1 - i);
                    if c_val ~= 0 && s_val ~= 0
                        prod_cs = gf_exp(gf_log(c_val + 1) + gf_log(s_val + 1) + 1);
                        d = bitxor(d, prod_cs);
                    end
                end
                
                if d == 0
                    m = m + 1;
                else
                    T_poly = C_poly;
                    log_scale = mod(gf_log(d + 1) - gf_log(b + 1), 255);
                    for i = 0:(36 - m)
                        b_val = B_poly(i + 1);
                        if b_val ~= 0
                            term = gf_exp(log_scale + gf_log(b_val + 1) + 1);
                            C_poly(i + 1 + m) = bitxor(C_poly(i + 1 + m), term);
                        end
                    end
                    if 2 * L <= n_step
                        L = n_step + 1 - L;
                        B_poly = T_poly;
                        b = d;
                        m = 1;
                    else
                        m = m + 1;
                    end
                end
            end
            
            if L > 18
                cnumerr(idx) = -1;
                continue;
            end
            
            acc = zeros(255, 1);
            for deg = 0:L
                c_val = C_poly(deg + 1);
                if c_val ~= 0
                    col_vals = chien_eval(:, deg + 1);
                    nz_c = (col_vals ~= 0);
                    prod_vec = zeros(255, 1);
                    prod_vec(nz_c) = gf_exp(gf_log(c_val + 1) + gf_log(col_vals(nz_c) + 1) + 1);
                    acc = bitxor(acc, prod_vec);
                end
            end
            
            errLocs = find(acc == 0);
            if length(errLocs) ~= L
                cnumerr(idx) = -1;
            else
                cnumerr(idx) = L;
                r_row = R(idx, :);
                r_row(errLocs) = 1 - r_row(errLocs);
                M_hat(idx, :) = r_row(1:131);
            end
        end
        
        out1 = M_hat;
        out2 = cnumerr;
        
    otherwise
        error('Mode must be ''encode'' or ''decode''');
end
end