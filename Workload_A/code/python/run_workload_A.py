"""Workload A: harness validation and CFAR.  Run:  python3 run_workload_A.py [A1 A2 ...]
Writes results/*.mat (shared field names) and figs/*.png (shared dark style)."""
import sys, os, time, json
import numpy as np
from scipy import io, stats
from harness import *
from plotstyle import setup, save, C, TEST_COLORS, TEST_NAMES, plt

setup()
HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "..", "results", "mat"); FIG = os.path.join(HERE, "..", "..", "results", "figures")
os.makedirs(RES, exist_ok=True); os.makedirs(FIG, exist_ok=True)

P = steer(N, THETA_T)
R0 = make_cov(N, SIGMA2, THETA_J, JNR_DB)
PRP = np.real(P.conj() @ np.linalg.solve(R0, P))


def cfg(**kw):
    c = dict(N=N, sigma2=SIGMA2, theta_t=THETA_T, theta_j=np.array(THETA_J),
             jnr_dB=JNR_DB, Pfa=PFA)
    c.update(kw)
    return c


def savemat(name, cfgd, xaxis, xlabel, curves, curve_names, takeaway, **extra):
    d = dict(exp=name, cfg=cfgd, xaxis=np.asarray(xaxis), xlabel=xlabel,
             curves=np.asarray(curves), curve_names=np.array(curve_names, dtype=object),
             takeaway=takeaway)
    d.update(extra)
    io.savemat(os.path.join(RES, name + ".mat"), d, do_compression=True)


def alpha_for(snr):
    return np.sqrt(snr / PRP)


# ------------------------------------------------------------------ A1
def A1(seed=101):
    """Known-R matched filter: Pfa = exp(-eta), Pd = Marcum-Q."""
    rng = np.random.default_rng(seed)
    Ri = np.linalg.inv(R0); w = Ri @ P
    M0 = 1_000_000
    T0 = []
    for s in range(0, M0, 100000):
        x, _ = gen_data(R0, 0, 100000, 0.0, P, rng)
        T0.append(np.abs(x @ w.conj()) ** 2 / PRP)
    T0 = np.concatenate(T0)
    eta = np.linspace(0, 13, 53)
    pfa_mc = np.array([(T0 > e).mean() for e in eta])
    eta3 = -np.log(PFA)
    snr_dB = np.arange(-2, 19, 1.0); M1 = 40000
    pd_mc = []
    for sd in snr_dB:
        x, _ = gen_data(R0, 0, M1, alpha_for(10 ** (sd / 10)), P, rng)
        pd_mc.append((np.abs(x @ w.conj()) ** 2 / PRP > eta3).mean())
    pd_mc = np.array(pd_mc); pd_th = pd_mf(eta3, 10 ** (snr_dB / 10))

    fig, ax = plt.subplots(1, 2, figsize=(7.2, 4.4))
    ax[0].semilogy(eta, np.exp(-eta), color=C["th"], ls="--", lw=1.2, label=r"theory $e^{-\eta}$")
    ax[0].semilogy(eta, pfa_mc, "o", ms=3.5, color=C["amf"], label=r"MC, $10^6$ trials")
    ax[0].axhline(PFA, color=C["grey"], ls=":", lw=1); ax[0].axvline(eta3, color=C["grey"], ls=":", lw=1)
    ax[0].set_xlabel(r"threshold $\eta$"); ax[0].set_ylabel(r"$P_{FA}$"); ax[0].set_ylim(5e-6, 1.5)
    ax[0].set_title("Known R, H0"); ax[0].legend(loc="lower left")
    ax[1].plot(snr_dB, pd_th, color=C["th"], ls="--", lw=1.2, label=r"Marcum $Q_1(\sqrt{2\,\mathrm{SNR}},\sqrt{2\eta})$")
    ax[1].plot(snr_dB, pd_mc, "o", ms=3.5, color=C["amf"], label=r"MC, $4\times10^4$ trials")
    ax[1].set_xlabel("SNR (dB)"); ax[1].set_ylabel(r"$P_D$"); ax[1].set_title(r"Known R, H1, $P_{FA}=10^{-3}$")
    ax[1].legend(loc="upper left")
    save(fig, os.path.join(FIG, "A1_mf.png"))
    sel = pfa_mc > 1e-5
    err_pfa = np.max(np.abs(pfa_mc[sel] - np.exp(-eta[sel])) / np.sqrt(np.exp(-eta[sel]) / M0))
    err_pd = np.max(np.abs(pd_mc - pd_th))
    savemat("A1_mf", cfg(M=M0, seed=seed), snr_dB, "SNR (dB)", np.vstack([pd_mc, pd_th]),
            ["Pd MC", "Pd Marcum"], "Known-R MF matches exp(-eta) and Marcum-Q",
            eta=eta, pfa_mc=pfa_mc, pfa_th=np.exp(-eta))
    return dict(max_pfa_err_sigmas=float(err_pfa), max_pd_abs_err=float(err_pd),
                pfa_at_eta3=float((T0 > eta3).mean()), snr_pd90_dB=float(np.interp(0.9, pd_th, snr_dB)))


# ------------------------------------------------------------------ A2
def A2(seed=202):
    """Empirical Pfa vs threshold: Kelly vs (1-eta)^(K-N+1); AMF, Rao vs exact rho-integrals."""
    rng = np.random.default_rng(seed)
    Ks = [18, 24, 32, 48]; M = 400_000
    out = {}
    fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.4))
    ls_cols = [C["amf"], C["kelly"], C["rao"], C["c4"]]
    for ki, K in enumerate(Ks):
        T, _ = sim_stats(R0, K, M, 0.0, P, rng)
        res = {}
        for t in range(3):
            hi = np.quantile(T[:, t], 1 - 3e-5)
            eta = np.geomspace(0.05, hi, 40) if t == 0 else np.linspace(0, hi, 40)
            mc = np.array([(T[:, t] > e).mean() for e in eta])
            th = np.array([pfa_theory(t, e, N, K) for e in eta])
            ax[t].semilogy(eta, th, color=ls_cols[ki], lw=1.3, label=f"K={K}")
            ax[t].semilogy(eta[::2], mc[::2], "o", ms=2.6, color=ls_cols[ki], mfc="none")
            sel = mc > 2e-5
            res[TEST_NAMES[t]] = float(np.max(np.abs(mc[sel] - th[sel]) / np.sqrt(th[sel] / M)))
            et = eta_theory(t, N, K, PFA)
            res[TEST_NAMES[t] + " Pfa@eta_exact"] = float((T[:, t] > et).mean())
        out[K] = res
    titles = [r"AMF: $\int(1+\eta\rho)^{-L}f(\rho)d\rho$", r"Kelly: $(1-\eta)^{K-N+1}$",
              r"Rao: $\int_\eta^1(1-\eta/\rho)^{L}f(\rho)d\rho$"]
    for t in range(3):
        ax[t].set_title(titles[t], fontsize=10); ax[t].set_xlabel(r"threshold $\eta$")
        ax[t].set_ylim(1e-5, 1.2); ax[t].axhline(PFA, color=C["grey"], ls=":", lw=1)
    ax[0].set_xscale("log"); ax[0].set_xlabel(r"threshold $\eta$ (log)")
    ax[0].set_ylabel(r"$P_{FA}$"); ax[1].legend(loc="lower left", title="line: theory, o: MC", title_fontsize=8)
    save(fig, os.path.join(FIG, "A2_pfa.png"))
    savemat("A2_pfa", cfg(K=np.array(Ks), M=M, seed=seed), np.array(Ks), "K",
            np.array([[out[K][n] for n in TEST_NAMES] for K in Ks]), TEST_NAMES,
            "Empirical Pfa(eta) of all three adaptive tests matches exact finite-K theory")
    return out


# ------------------------------------------------------------------ A3
LAYOUTS = {
    "L1: 3 jammers, 35 dB (baseline)": dict(theta=[-40, 10, 20], jnr=[35, 35, 35], s2=1.0),
    "L2: 1 jammer at 5 deg, 50 dB": dict(theta=[5], jnr=[50], s2=1.0),
    "L3: 6 jammers, 20-45 dB": dict(theta=[-60, -35, -15, 15, 35, 60], jnr=[20, 25, 30, 35, 40, 45], s2=1.0),
    "L4: white noise, sigma2 = 10": dict(theta=[], jnr=[], s2=10.0),
}


def A3(seed=303, K=24, M=600_000):
    rng = np.random.default_rng(seed)
    names = list(LAYOUTS)
    eta_tab = np.zeros((len(names), 3)); eta_load = np.zeros(len(names))
    curves = []
    load = lambda S: S + 10.0 * K * np.eye(N)  # negative control: loading 10 dB above sigma2=1 (S is a sum)
    for i, nm in enumerate(names):
        L = LAYOUTS[nm]
        R = make_cov(N, L["s2"], L["theta"], L["jnr"]) if L["theta"] else L["s2"] * np.eye(N, dtype=complex)
        T, _ = sim_stats(R, K, M, 0.0, P, rng)
        eta_tab[i] = np.quantile(T, 1 - PFA, axis=0)
        curves.append(T)
        Tl, _ = sim_stats(R, K, 200_000, 0.0, P, rng, Strans=load)
        eta_load[i] = np.quantile(Tl[:, 0], 1 - PFA)
    eta_ex = np.array([eta_theory(t, N, K, PFA) for t in range(3)])
    # pooled MC error bar on eta: delta-method via density at the quantile
    fig, ax = plt.subplots(1, 3, figsize=(7.6, 3.7))
    lcols = [C["amf"], C["kelly"], C["rao"], C["c4"]]
    for t in range(3):
        hi = eta_ex[t] * 1.6 if t == 0 else min(1, eta_ex[t] * 1.6)
        eg = np.linspace(0, hi, 60)
        for i in range(len(names)):
            mc = np.array([(curves[i][:, t] > e).mean() for e in eg])
            ax[t].semilogy(eg, mc, color=lcols[i], lw=2.4 - 0.45 * i, alpha=0.9, label=names[i].split(":")[0])
        ax[t].axhline(PFA, color=C["grey"], ls=":", lw=1); ax[t].axvline(eta_ex[t], color=C["th"], ls="--", lw=0.9)
        ax[t].set_title(TEST_NAMES[t]); ax[t].set_xlabel(r"threshold $\eta$"); ax[t].set_ylim(3e-5, 1.2)
    ax[0].set_ylabel(r"$P_{FA}$"); ax[2].legend(loc="upper right")
    save(fig, os.path.join(FIG, "A3_cfar.png"))
    # eigenvalue spread of the 4 layouts (to show they really differ)
    conds = []
    for nm in names:
        L = LAYOUTS[nm]
        R = make_cov(N, L["s2"], L["theta"], L["jnr"]) if L["theta"] else L["s2"] * np.eye(N)
        ev = np.linalg.eigvalsh(R); conds.append(ev.max() / ev.min())
    savemat("A3_cfar", cfg(K=K, M=M, seed=seed), np.arange(len(names)) + 1, "layout",
            eta_tab, TEST_NAMES, "Unloaded thresholds identical across layouts (CFAR); loaded AMF thresholds are not",
            layout_names=np.array(names, dtype=object), eta_exact=eta_ex, eta_loaded_amf=eta_load,
            cond_R=np.array(conds))
    return dict(names=names, eta=eta_tab.tolist(), eta_exact=eta_ex.tolist(),
                eta_loaded_amf=eta_load.tolist(), cond=conds)


# ------------------------------------------------------------------ A4
def A4(seed=404):
    """SINR loss of w = S^-1 p vs the RMB law Beta(K-N+2, N-1), mean (K-N+2)/(K+1)."""
    rng = np.random.default_rng(seed)
    Ks = np.array([17, 18, 20, 22, 24, 26, 29, 32, 36, 40, 48, 56, 64, 80, 96, 128, 160])
    Mk = 20000
    mean_mc, lo, hi, rho29 = [], [], [], None
    for K in Ks:
        _, X = gen_data(R0, K, Mk, 0.0, P, rng)
        S = X @ np.conj(np.transpose(X, (0, 2, 1)))
        w = np.linalg.solve(S, np.broadcast_to(P, (Mk, N))[..., None])[..., 0]
        num = np.abs(w.conj() @ P) ** 2
        den = np.real(np.einsum("mi,ij,mj->m", w.conj(), R0, w)) * PRP
        rho = num / den
        mean_mc.append(rho.mean()); lo.append(np.quantile(rho, 0.1)); hi.append(np.quantile(rho, 0.9))
        if K == 29: rho29 = rho
    mean_mc = np.array(mean_mc)
    kk = np.arange(17, 161)
    fig, ax = plt.subplots(1, 2, figsize=(7.4, 4.4), gridspec_kw=dict(width_ratios=[1.45, 1]))
    ax[0].fill_between(Ks, 10 * np.log10(lo), 10 * np.log10(hi), color=C["amf"], alpha=0.18, lw=0, label="MC 10-90% band")
    ax[0].plot(kk, 10 * np.log10(rmb_mean(N, kk)), color=C["th"], ls="--", lw=1.2, label=r"RMB $(K-N+2)/(K+1)$")
    ax[0].plot(Ks, 10 * np.log10(mean_mc), "o", ms=4, color=C["amf"], label="MC mean")
    ax[0].axhline(-3.01, color=C["kelly"], ls=":", lw=1); ax[0].axvline(29, color=C["kelly"], ls=":", lw=1)
    ax[0].annotate("3 dB at K = 2N-3 = 29", (29, -3.01), (36, -6.2), color=C["kelly"], fontsize=9,
                   arrowprops=dict(arrowstyle="->", color=C["kelly"]))
    ax[0].set_xscale("log"); ax[0].xaxis.set_minor_formatter(plt.NullFormatter()); ax[0].set_xticks([17, 24, 32, 48, 64, 96, 160]); ax[0].set_xticklabels([17, 24, 32, 48, 64, 96, 160])
    ax[0].set_xlabel("K (training snapshots)"); ax[0].set_ylabel("mean SINR loss (dB)"); ax[0].legend(loc="lower right")
    ax[0].set_title("Average SINR loss vs K")
    rr = np.linspace(0, 1, 300)
    ax[1].hist(rho29, bins=50, density=True, color=C["amf"], alpha=0.55, histtype="stepfilled", label="MC, K = 29")
    ax[1].plot(rr, stats.beta(29 - N + 2, N - 1).pdf(rr), color=C["th"], ls="--", lw=1.3, label="Beta(15, 15)")
    ax[1].set_xlabel(r"loss factor $\rho$"); ax[1].set_ylabel("density"); ax[1].legend(loc="upper left")
    ax[1].set_title(r"Distribution at K = 29")
    save(fig, os.path.join(FIG, "A4_sinr.png"))
    ks_stat = stats.kstest(rho29, stats.beta(15, 15).cdf)
    savemat("A4_sinr", cfg(K=Ks, M=Mk, seed=seed), Ks, "K", np.vstack([mean_mc, rmb_mean(N, Ks)]),
            ["mean loss MC", "RMB mean"], "SINR loss follows Beta(K-N+2,N-1); 3 dB at K=29")
    return dict(K=Ks.tolist(), mean_mc_dB=(10 * np.log10(mean_mc)).round(3).tolist(),
                rmb_dB=(10 * np.log10(rmb_mean(N, Ks))).round(3).tolist(),
                mean29=float(rho29.mean()), ks_p=float(ks_stat.pvalue))


# ------------------------------------------------------------------ A5
def A5(seed=505, Ks=(24, 48), M=30000):
    """H1 path: MC Pd (MC-calibrated thresholds) vs exact finite-K Pd."""
    rng = np.random.default_rng(seed)
    snr_dB = np.arange(4, 26, 1.0)
    fig, ax = plt.subplots(1, len(Ks), figsize=(7.4, 4.5), sharey=True)
    out = {}
    eta_cv = -np.log(PFA)
    for j, K in enumerate(Ks):
        eta_mc = calib(R0, N, K, PFA, rng, M=1_000_000)
        eta_ex = [eta_theory(t, N, K, PFA) for t in range(3)]
        pdmc = np.zeros((len(snr_dB), 3)); pdth = np.zeros_like(pdmc)
        for i, sd in enumerate(snr_dB):
            snr = 10 ** (sd / 10)
            T, _ = sim_stats(R0, K, M, alpha_for(snr), P, rng)
            pdmc[i] = (T > eta_mc).mean(axis=0)
            pdth[i] = [pd_theory(t, eta_ex[t], N, K, snr) for t in range(3)]
        ax[j].plot(snr_dB, pd_mf(eta_cv, 10 ** (snr_dB / 10)), color=C["cv"], ls=":", lw=1.4, label="clairvoyant MF")
        for t in range(3):
            ax[j].plot(snr_dB, pdth[:, t], color=TEST_COLORS[t], lw=1.4, label=TEST_NAMES[t] + " theory")
            ax[j].plot(snr_dB, pdmc[:, t], "o", ms=3, color=TEST_COLORS[t], mfc="none")
        ax[j].set_title(f"K = {K}  (line: exact, o: MC)"); ax[j].set_xlabel("SNR (dB)")
        out[K] = dict(max_abs_err=float(np.max(np.abs(pdmc - pdth))), eta_mc=eta_mc.tolist(), eta_ex=eta_ex)
    ax[0].set_ylabel(r"$P_D$  at $P_{FA}=10^{-3}$"); ax[0].legend(loc="upper left", fontsize=7.8)
    save(fig, os.path.join(FIG, "A5_pd.png"))
    savemat("A5_pd", cfg(K=np.array(Ks), M=M, seed=seed), snr_dB, "SNR (dB)", pdmc, TEST_NAMES,
            "MC Pd with MC thresholds matches exact finite-K Pd for all three tests", pd_theory=pdth)
    return out


# ------------------------------------------------------------------ A6
def A6(seed=606, M=1_000_000):
    rng = np.random.default_rng(seed)
    Ks = [17, 18, 20, 24, 29, 32, 48, 64, 96]
    ex = np.array([[eta_theory(t, N, K, PFA) for t in range(3)] for K in Ks])
    mc = np.array([calib(R0, N, K, PFA, rng, M=M) for K in Ks])
    savemat("A6_thresholds", cfg(K=np.array(Ks), M=M, seed=seed), np.array(Ks), "K",
            ex, TEST_NAMES, "Reference unloaded thresholds eta(K) at Pfa=1e-3 (S = X X^H convention)",
            eta_mc=mc, eta_mf=-np.log(PFA))
    # how many trials are needed for a 10% Pfa accuracy?  rel sd = sqrt((1-Pfa)/(M Pfa))
    return dict(K=Ks, exact=ex.round(5).tolist(), mc=mc.round(5).tolist(),
                rel_err=np.abs(mc / ex - 1).round(4).tolist())


if __name__ == "__main__":
    todo = sys.argv[1:] or ["A1", "A2", "A3", "A4", "A5", "A6"]
    allres = {}
    for nm in todo:
        t = time.time(); r = globals()[nm](); allres[nm] = r
        print(nm, f"{time.time()-t:.1f}s", json.dumps(r, default=str)[:1500], flush=True)
    with open(os.path.join(RES, "..", "tables", "summary_" + "_".join(todo) + ".json"), "w") as f:
        json.dump(allres, f, indent=1, default=str)
