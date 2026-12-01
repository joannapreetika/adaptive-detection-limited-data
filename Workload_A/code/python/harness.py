"""Python mirror of the five shared MATLAB functions (steer, make_cov, gen_data,
detect, calib) plus exact finite-K theory for AMF / Kelly / Rao.

Conventions (same as the MATLAB files):
  * S = X X^H  (unnormalised sum of training outer products)
  * tA = |p^H S^-1 x|^2 / (p^H S^-1 p),   beta = x^H S^-1 x
  * AMF = tA, Kelly = tA/(1+beta), Rao = tA/((1+beta)(1+beta-tA))
"""
import numpy as np
from scipy import stats, integrate, optimize

# ---------------- shared scenario ----------------
N = 16
SIGMA2 = 1.0
THETA_T = 0.0
THETA_J = [-40.0, 10.0, 20.0]
JNR_DB = 35.0
PFA = 1e-3
NAMES = ["AMF (Wald)", "Kelly (GLRT)", "Rao"]


def steer(N, theta_deg):
    n = np.arange(N)
    return np.exp(1j * np.pi * n * np.sin(np.deg2rad(theta_deg)))


def make_cov(N, sigma2, theta_j, jnr_dB):
    R = sigma2 * np.eye(N, dtype=complex)
    jnr = np.atleast_1d(jnr_dB) * np.ones(len(theta_j))
    for th, j in zip(theta_j, jnr):
        a = steer(N, th)
        R += sigma2 * 10 ** (j / 10) * np.outer(a, a.conj())
    return R


def cn(rng, *shape):
    return (rng.standard_normal(shape) + 1j * rng.standard_normal(shape)) / np.sqrt(2)


def gen_data(R, K, M, alpha, p, rng):
    """x: (M,N) test vectors, X: (M,N,K) training. alpha scalar or (M,)."""
    N = R.shape[0]
    L = np.linalg.cholesky(R)
    x = cn(rng, M, N) @ L.T + np.outer(np.broadcast_to(alpha, (M,)), p)
    X = L @ cn(rng, M, N, K)
    return x, X


def detect(x, S, p):
    """x (M,N), S (M,N,N), p (N,) -> T (M,3) = [AMF, Kelly, Rao]."""
    M, N = x.shape
    rhs = np.stack([np.broadcast_to(p, (M, N)), x], axis=2)  # (M,N,2)
    sol = np.linalg.solve(S, rhs)
    Sip, Six = sol[..., 0], sol[..., 1]
    pSp = np.real(np.einsum("n,mn->m", p.conj(), Sip))
    pSx = np.einsum("n,mn->m", p.conj(), Six)
    beta = np.real(np.einsum("mn,mn->m", x.conj(), Six))
    tA = np.abs(pSx) ** 2 / pSp
    T = np.column_stack([tA, tA / (1 + beta), tA / ((1 + beta) * (1 + beta - tA))])
    return T, tA, beta


def sim_stats(R, K, M, alpha, p, rng, Strans=None, chunk=20000):
    """Run M trials, return T (M,3) and beta (M,)."""
    out, bet = [], []
    for s in range(0, M, chunk):
        m = min(chunk, M - s)
        x, X = gen_data(R, K, m, alpha, p, rng)
        S = X @ np.conj(np.transpose(X, (0, 2, 1)))
        if Strans is not None:
            S = Strans(S)
        T, _, b = detect(x, S, p)
        out.append(T); bet.append(b)
    return np.vstack(out), np.concatenate(bet)


def calib(R, N, K, Pfa, rng, M=None, Strans=None, p=None):
    """MC threshold per detector: (1-Pfa) quantile of H0 statistics."""
    if p is None:
        p = steer(N, THETA_T)
    if M is None:
        M = int(np.ceil(200 / Pfa))
    T, _ = sim_stats(R, K, M, 0.0, p, rng, Strans)
    return np.quantile(T, 1 - Pfa, axis=0)


# ---------------- exact finite-K theory ----------------
# Loss factor rho = 1/(1+beta-tA) ~ Beta(L+1, N-1), L = K-N+1, same under H0/H1.
# Given rho: F = tA*rho = |z|^2/w, z~CN(sqrt(SNR*rho),1), w~Gamma(L,1).
#   AMF  : tA > eta        <=> F > eta*rho
#   Kelly: tA/(1+beta)>eta <=> F > eta/(1-eta)
#   Rao  : T = rho*F/(1+F) > eta <=> F > c/(1-c), c = eta/rho (needs rho>eta)

def _rho(N, K):
    return stats.beta(K - N + 2, N - 1)


def _gl(n=200):
    x, w = np.polynomial.legendre.leggauss(n)
    return x, w


def _F_sf(g, L, snr_rho):
    """P(F > g), F = |z|^2/w; uses noncentral F(2, 2L)."""
    g = np.asarray(g, float)
    if np.all(np.asarray(snr_rho) == 0):
        return (1 + g) ** (-L)
    return stats.ncf.sf(L * g, 2, 2 * L, 2 * snr_rho)


def pfa_theory(test, eta, N, K):
    return pd_theory(test, eta, N, K, 0.0)


def pd_theory(test, eta, N, K, snr, nq=200):
    L = K - N + 1
    rv = _rho(N, K)
    xg, wg = _gl(nq)
    if test == 1:  # Kelly
        lo, hi = 0.0, 1.0
    elif test == 0:
        lo, hi = 0.0, 1.0
    else:
        lo, hi = min(eta, 1.0), 1.0
        if lo >= 1:
            return 0.0
    r = 0.5 * (hi - lo) * xg + 0.5 * (hi + lo)
    wr = 0.5 * (hi - lo) * wg * rv.pdf(r)
    if test == 0:
        g = eta * r
    elif test == 1:
        g = np.full_like(r, eta / (1 - eta))
    else:
        c = eta / r
        g = c / (1 - c)
    return float(np.sum(wr * _F_sf(g, L, snr * r)))


def eta_theory(test, N, K, Pfa):
    if test == 1:
        return 1 - Pfa ** (1 / (K - N + 1))
    if test == 0:
        f = lambda le: np.log(pfa_theory(0, np.exp(le), N, K)) - np.log(Pfa)
        return float(np.exp(optimize.brentq(f, -10, 10)))
    f = lambda e: np.log(pfa_theory(2, e, N, K)) - np.log(Pfa)
    return float(optimize.brentq(f, 1e-9, 1 - 1e-9))


def pd_mf(eta, snr):
    """Known-R matched filter: 2T ~ chi'^2_2(2 SNR); = Marcum Q1(sqrt(2SNR), sqrt(2eta))."""
    return stats.ncx2.sf(2 * eta, 2, 2 * np.asarray(snr)) if np.any(snr) else np.exp(-eta)


def rmb_mean(N, K):
    return (K - N + 2) / (K + 1)
