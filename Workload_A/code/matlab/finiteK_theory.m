function out = finiteK_theory(what, test, eta, N, K, snr)
% FINITEK_THEORY  Exact Pfa / Pd of the unloaded AMF, Kelly and Rao tests (test = 1,2,3).
%   out = finiteK_theory('pd', test, eta, N, K, snr)   (snr = |alpha|^2 p'R^-1 p, linear)
%   out = finiteK_theory('pfa', test, eta, N, K)
%   out = finiteK_theory('eta', test, Pfa, N, K)       (threshold for a target Pfa)
% Loss factor rho = 1/(1+beta-tA) ~ Beta(L+1, N-1), L = K-N+1.  Given rho,
% F = tA*rho = |z|^2/w with z ~ CN(sqrt(snr*rho),1), w ~ Gamma(L,1), i.e. L*F ~ ncF(2, 2L, 2 snr rho).
%   AMF: F > eta*rho     Kelly: F > eta/(1-eta)     Rao: F > c/(1-c), c = eta/rho (rho > eta)
% Needs Statistics and Machine Learning Toolbox (betapdf, ncfcdf).
if nargin < 6, snr = 0; end
L = K - N + 1;
switch lower(what)
    case 'pfa', out = pdcore(test, eta, N, K, 0, L);
    case 'pd',  out = pdcore(test, eta, N, K, snr, L);
    case 'eta'
        Pfa = eta;
        if test == 2, out = 1 - Pfa^(1/L); return; end
        if test == 1
            f = @(le) log(pdcore(1, exp(le), N, K, 0, L)) - log(Pfa);
            out = exp(fzero(f, [-10 10]));
        else
            f = @(e) log(pdcore(3, e, N, K, 0, L)) - log(Pfa);
            out = fzero(f, [1e-9 1-1e-9]);
        end
end
end

function P = pdcore(test, eta, N, K, snr, L)
fr = @(r) betapdf(r, L+1, N-1);
sf = @(g, r) Fsf(g, L, snr*r);
switch test
    case 1, P = integral(@(r) fr(r).*sf(eta*r, r), 0, 1);
    case 2, P = integral(@(r) fr(r).*sf(eta/(1-eta)*ones(size(r)), r), 0, 1);
    case 3
        if eta >= 1, P = 0; return; end
        P = integral(@(r) fr(r).*sf((eta./r)./(1-eta./r), r), eta, 1);
end
end

function s = Fsf(g, L, d)
if all(d == 0), s = (1+g).^(-L);
else, s = 1 - ncfcdf(L*g, 2, 2*L, 2*d);
end
end
