#!/usr/bin/env python3
"""Extra sections of the sampling-fraction page (2026-11-16).
  <o>_4x4.png       4x4 beam, all energies: fS, fC (fit a + b lnE), C/S, linearity, resolution S, C, S+C
  <o>_tilt.png      tilt scan 0/1/2.5/5/10 deg (sampling_tilt_*, 4x4 beam aimed at the face centre) + sampling_w_tilt_0:
                    fS, fC, containment, sigma/mean, rho(S,C), skewness vs tilt
  <o>_tiltzoom.png   same as _tilt, zoom on 0-3.5 deg (fine scan sampling_tiltf_*)
  <o>_tiltres.png   resolution fits a/sqrt(E) (+) b per tilt (3, 20, 200 GeV) and S, C distributions at 0 vs 2.5 deg
  <o>_tiltlog.png    tilt scan on a log angle axis (17 angles), with geometric angle bands
  <o>_tiltcrit.png   critical angle: excess variance of S and fraction of events with S > 1.5 x median vs angle
  <o>_shape.png     4x4: f(E)/f(20)-1 with models a+b lnE, a+b lnE+c/E, cubic in lnE
  <o>_long.png      longitudinal profile (sampling_long, VecSliceS/C/Abs): dE/dz, local fS, fC, C/S vs depth, containment
  <o>_extra.json    all numbers
Usage: sf_extra.py --sim <sim dir> --ref4x4 <dir with merged 4x4 sf_E*.root> -o e
"""
import argparse, glob, json, os, re
import numpy as np, uproot, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument("--sim", required=True); ap.add_argument("--ref4x4", required=True); ap.add_argument("-o", default="e")
a = ap.parse_args()
BR = ["AllScintFibers_EnergyDepTotal", "AllCherFibers_EnergyDepTotal", "EnergyDepCalo", "PrimaryParticleEnergy", "EscapedEnergyd", "EscapedEnergyl"]
OUT = {}


def load(f, br=BR):
    if not os.path.exists(f): return None
    with open(f, "rb") as source, uproot.open(source) as root_file:
        return root_file["DREMTubesout"].arrays(br, library="np")


def skew(x):
    x = x - x.mean(); return float((x ** 3).mean() / x.std() ** 3)


def stats(d):
    e0 = d["PrimaryParticleEnergy"]; n = len(e0)
    S, C, D = d["AllScintFibers_EnergyDepTotal"] / e0, d["AllCherFibers_EnergyDepTotal"] / e0, d["EnergyDepCalo"] / e0
    r = {"n": n}
    for k, v in (("fS", S), ("fC", C), ("cont", D), ("SC", S / S.mean() + C / C.mean())):
        m, s = v.mean(), v.std(ddof=1)
        r[k] = [float(m), float(s / np.sqrt(n))]; r[k + "_res"] = [float(s / m), float(s / m / np.sqrt(2 * (n - 1)))]
        r[k + "_skew"] = [skew(v), float(np.sqrt(6 / n))]
    rho = float(np.corrcoef(S, C)[0, 1]); r["rho"] = [rho, float((1 - rho ** 2) / np.sqrt(n - 1))]
    fh = float((S > 1.5 * np.median(S)).mean()); r["frac_hi"] = [fh, float(np.sqrt(max(fh * (1 - fh), 1 / n) / n))]
    for k, b in (("back", "EscapedEnergyd"), ("lat", "EscapedEnergyl")):
        if b in d: v = d[b] / e0; r[k] = [float(v.mean()), float(v.std(ddof=1) / np.sqrt(n))]
    return r


def fit_res(Es, res):  # sigma/mean = a/sqrt(E) (+) b, least squares on squares; res = [(val, err)] (fractions)
    Es = np.asarray(Es, float); y = np.array([v[0] for v in res]) ** 2; ey = 2 * np.array([v[0] * v[1] for v in res])
    A = np.vstack([1 / Es, np.ones_like(Es)]).T / ey[:, None]; p, *_ = np.linalg.lstsq(A, y / ey, rcond=None)
    cov = np.linalg.inv(A.T @ A); a2, b2 = p; ea2, eb2 = np.sqrt(np.diag(cov))
    a_ = np.sqrt(max(a2, 0)); b_ = np.sqrt(max(b2, 0))
    return {"a": 100 * a_, "a_err": 100 * ea2 / (2 * a_) if a_ > 0 else np.nan,
            "b": 100 * b_, "b_err": 100 * eb2 / (2 * b_) if b_ > 0 else 100 * np.sqrt(eb2), "b2": float(b2)}


def fit_lnE(Es, vals):  # f = p0 + p1 ln(E/20)
    x = np.log(np.asarray(Es, float) / 20); y = np.array([v[0] for v in vals]); e = np.array([v[1] for v in vals])
    A = np.vstack([np.ones_like(x), x]).T / e[:, None]; p, *_ = np.linalg.lstsq(A, y / e, rcond=None)
    cov = np.linalg.inv(A.T @ A); chi2 = float((((A @ p) - y / e) ** 2).sum())
    return {"p0": p[0], "p1": p[1], "p1_err": float(np.sqrt(cov[1, 1])), "chi2": chi2, "ndf": len(x) - 2,
            "rel_per_decade": 100 * p[1] * np.log(10) / p[0], "rel_per_decade_err": 100 * np.sqrt(cov[1, 1]) * np.log(10) / p[0]}


# ---------------------------------------------------------------- 1. 4x4, all energies
files = sorted(glob.glob(os.path.join(a.ref4x4, "sf_E*.root")), key=lambda f: float(re.search(r"sf_E([\d.]+)\.root", f).group(1)))
R4 = {}
for f in files:
    E = float(re.search(r"sf_E([\d.]+)\.root", f).group(1)); R4[E] = stats(load(f))
Es = sorted(R4)
if Es:
    fig, ax = plt.subplots(2, 3, figsize=(17, 9)); ax = ax.ravel(); o = {"E": Es, "n": [R4[E]["n"] for E in Es]}
    for k, c, lab in (("fS", "C0", "S"), ("fC", "C3", "C")):
        v = [R4[E][k] for E in Es]; F = fit_lnE(Es, v); o["fit_" + k] = F; o[k] = v
        ax[0].errorbar(Es, [100 * x[0] for x in v], [100 * x[1] for x in v], marker="o", ls="", color=c, label=f"{lab}")
        xx = np.geomspace(min(Es), max(Es), 50)
        ax[0].plot(xx, 100 * (F["p0"] + F["p1"] * np.log(xx / 20)), color=c, lw=1,
                   label=f"{lab}: a + b lnE, {F['rel_per_decade']:+.3f}±{F['rel_per_decade_err']:.3f} %/dec, χ²/ndf {F['chi2']:.1f}/{F['ndf']}")
        r20 = R4[20.0][k] if 20.0 in R4 else v[len(v) // 2]
        ax[2].errorbar(Es, [1000 * (x[0] / r20[0] - 1) for x in v], [1000 * x[1] / r20[0] for x in v], marker="o", ls="-", color=c, label=lab)
    ax[0].set_ylabel("f / E₀ [%]"); ax[0].set_title("Sampling fraction, fascio 4×4 (fit a + b·ln E)")
    cs = [R4[E]["fC"][0] / R4[E]["fS"][0] for E in Es]
    ecs = [cs[i] * np.hypot(R4[E]["fC"][1] / R4[E]["fC"][0], R4[E]["fS"][1] / R4[E]["fS"][0]) for i, E in enumerate(Es)]
    ax[1].errorbar(Es, cs, ecs, marker="o", color="C2"); ax[1].set_title("⟨C⟩/⟨S⟩"); o["CS"] = list(zip(cs, ecs))
    ax[2].set_title("Linearità: f(E)/f(20 GeV) − 1"); ax[2].set_ylabel("‰"); ax[2].axhline(0, color="k", lw=.8)
    o["res"] = {}
    for k, c, lab, mk in (("fS", "C0", "S", "o"), ("fC", "C3", "C", "s"), ("SC", "C2", "S+C", "^")):
        v = [R4[E][k + "_res"] for E in Es]; F = fit_res(Es, v); o["res"][lab] = F
        ax[3].errorbar(1 / np.sqrt(Es), [100 * x[0] for x in v], [100 * x[1] for x in v], marker=mk, ls="", color=c,
                       label=f"{lab}: {F['a']:.1f}%/√E ⊕ {F['b']:.2f}%")
        xx = np.linspace(0, 1, 50); ax[3].plot(xx, np.sqrt((F["a"] * xx) ** 2 + F["b"] ** 2), color=c, lw=1)
    ax[3].set_xlabel("1/√E [GeV^-½]"); ax[3].set_ylabel("σ/media [%]"); ax[3].set_title("Risoluzione (energia depositata nelle fibre)")
    for k, c, lab in (("fS", "C0", "S"), ("fC", "C3", "C")):
        ax[4].errorbar(Es, [R4[E][k + "_skew"][0] for E in Es], [R4[E][k + "_skew"][1] for E in Es], marker="o", color=c, label=lab)
    ax[4].set_title("Skewness"); ax[4].axhline(0, color="k", lw=.8)
    ax[5].errorbar(Es, [R4[E]["rho"][0] for E in Es], [R4[E]["rho"][1] for E in Es], marker="o", color="C4"); ax[5].set_title("ρ(S, C) evento per evento")
    o["rho"] = [R4[E]["rho"] for E in Es]; o["skewS"] = [R4[E]["fS_skew"] for E in Es]; o["skewC"] = [R4[E]["fC_skew"] for E in Es]
    for i, x in enumerate(ax):
        if i != 3: x.set_xscale("log"); x.set_xlabel("E₀ [GeV]")
        x.grid(alpha=.3)
        if x.get_legend_handles_labels()[0]: x.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(f"{a.o}_4x4.png", dpi=100); plt.close(fig); OUT["4x4"] = o
    # shape of f(E): f(E)/f(20) - 1 with three models (weighted least squares on f)
    Ea = np.array(Es, float); x = np.log(Ea / 20); MOD = {"a + b·lnE": [np.ones_like(x), x], "a + b·lnE + c/E": [np.ones_like(x), x, 1 / Ea],
                                                       "cubico in lnE": [np.ones_like(x), x, x ** 2, x ** 3]}
    fig, ax = plt.subplots(1, 2, figsize=(15, 4.8)); o["models"] = {}
    xx = np.geomspace(Ea.min(), Ea.max(), 200); X = np.log(xx / 20)
    for i, k in enumerate(("fS", "fC")):
        y = np.array([R4[E][k][0] for E in Es]); e = np.array([R4[E][k][1] for E in Es]); y20 = R4[20.0][k][0]
        ax[i].errorbar(Ea, 1000 * (y / y20 - 1), 1000 * e / y20, fmt="o", color="k", label=f"{k}, 4×4 (stat.)")
        o["models"][k] = {}
        for (name, cols), c in zip(MOD.items(), ("C0", "C3", "C2")):
            M = np.vstack(cols).T; p, *_ = np.linalg.lstsq(M / e[:, None], y / e, rcond=None); chi = float(((((M @ p) - y) / e) ** 2).sum())
            ndf = len(y) - len(cols); o["models"][k][name] = {"chi2": chi, "ndf": ndf, "p": p.tolist(), "pulls": (((y - M @ p) / e)).tolist()}
            Mx = {"a + b·lnE": [np.ones_like(X), X], "a + b·lnE + c/E": [np.ones_like(X), X, 1 / xx], "cubico in lnE": [np.ones_like(X), X, X ** 2, X ** 3]}[name]
            ax[i].plot(xx, 1000 * (np.vstack(Mx).T @ p / y20 - 1), color=c, label=f"{name}: χ²/ndf {chi:.1f}/{ndf}")
        ax[i].axhline(0, color="k", lw=.6); ax[i].set_xscale("log"); ax[i].set_xlabel("E₀ [GeV]"); ax[i].set_ylabel(f"{k}(E)/{k}(20 GeV) − 1 [‰]")
        ax[i].grid(alpha=.3); ax[i].legend(fontsize=8); ax[i].set_title(f"Forma di {k}(E), fascio 4×4")
    fig.tight_layout(); fig.savefig(f"{a.o}_shape.png", dpi=100); plt.close(fig)

# geometry (DREMTubesDetectorConstruction): steel tubes r = 1 mm (pitch 2 mm in x, sqrt(3) mm in y), fibre d = 1 mm,
# module length L = 2500 mm; X0(steel) = 17.6 mm, effective X0 of the tube matrix ~ 25 mm; shower max from sampling_long.
_d, _p, _L, _X0 = 1.0, (np.sqrt(3), 2.0), 2500.0, (17.6, 25.0)
_zm = {3: 110.0, 20: 155.0, 200: 215.0}
deg = lambda r: float(np.degrees(np.arctan(r)))
GEO = {"d_over_L": {"range": (deg(_d / _L), deg(_d / _L) * 1.02)}, "pitch_over_L": {"range": (deg(_p[0] / _L), deg(_p[1] / _L))},
       "d_over_zmax": {"range": (deg(_d / max(_zm.values())), deg(_d / min(_zm.values())))},
       "pitch_over_zmax": {"range": (deg(_p[0] / max(_zm.values())), deg(_p[1] / min(_zm.values())))},
       "d_over_X0": {"range": (deg(_d / _X0[1]), deg(_d / _X0[0]))}, "pitch_over_X0": {"range": (deg(_p[0] / _X0[1]), deg(_p[1] / _X0[0]))},
       "zmax": _zm}

# ---------------------------------------------------------------- 2. tilt scan
TILTS = [(0.0, "sampling_tilt_0"), (1.0, "sampling_tilt_1"), (2.5, "sampling_tilt_2p5"), (5.0, "sampling_tilt_5"), (10.0, "sampling_tilt_10")]
# fine scan (2026-11-16/17): sampling_tiltf_* (3/20 GeV 2k ev, 200 GeV 1k ev), same configuration
for _t in ("0p05", "0p1", "0p25", "0p375", "0p5", "0p625", "0p75", "0p875", "1p5", "2", "3p5", "7"):
    if os.path.isdir(os.path.join(a.sim, "sampling_tiltf_" + _t, "merged")): TILTS.append((float(_t.replace("p", ".")), "sampling_tiltf_" + _t))
TILTS.sort()
TE = [3, 20, 200]
T = {}
for th, tag in TILTS:
    for E in TE:
        d = load(os.path.join(a.sim, tag, "merged", f"sf_E{E}.root"))
        if d is not None: T.setdefault(E, {})[th] = stats(d)
W0 = {E: stats(d) for E in TE if (d := load(os.path.join(a.sim, "sampling_w_tilt_0", "merged", f"sf_E{E}.root"))) is not None}
REF = {E: R4[float(E)] for E in TE if float(E) in R4}
if T:
    fig, ax = plt.subplots(2, 3, figsize=(17, 9)); ax = ax.ravel()
    panels = [("fS", "fS / fS(2.5°) − 1 [%]", "rel"), ("fC", "fC / fC(2.5°) − 1 [%]", "rel"), ("cont", "Edep/E₀ [%]", "abs"),
              ("fS_res", "σ_S/S [%]", "abs"), ("rho", "ρ(S, C)", "raw"), ("fS_skew", "skewness S", "raw")]
    for E, mk in zip(TE, "os^"):
        if E not in T: continue
        th = sorted(T[E])
        for i, (k, lab, mode) in enumerate(panels):
            v = [T[E][t][k] for t in th]
            if mode == "rel":
                b = T[E].get(2.5, T[E][th[0]])[k]; y = [100 * (x[0] / b[0] - 1) for x in v]; e = [100 * x[1] / b[0] for x in v]
            elif mode == "abs": y = [100 * x[0] for x in v]; e = [100 * x[1] for x in v]
            else: y = [x[0] for x in v]; e = [x[1] for x in v]
            ax[i].errorbar(th, y, e, marker=mk, label=f"{E} GeV ({'1k' if E == 200 else '1-2k'} ev)")
            if E in W0:  # high-stat tilt-0 point (5k ev)
                w = W0[E][k]; b = T[E].get(2.5, T[E][th[0]])[k]
                yy = 100 * (w[0] / b[0] - 1) if mode == "rel" else (100 * w[0] if mode == "abs" else w[0])
                ee = 100 * w[1] / b[0] if mode == "rel" else (100 * w[1] if mode == "abs" else w[1])
                ax[i].errorbar([-0.25], [yy], [ee], marker=mk, mfc="none", color=ax[i].lines[-1].get_color() if ax[i].lines else None, ls="")
    for i, (k, lab, mode) in enumerate(panels):
        ax[i].set_xlabel("tilt orizzontale = verticale = θ [°]"); ax[i].set_ylabel(lab); ax[i].grid(alpha=.3); ax[i].legend(fontsize=8)
        if mode == "rel": ax[i].axhline(0, color="k", lw=.8)
    fig.suptitle("Tilt orizzontale = verticale = θ (0° = fascio parallelo alle fibre); fascio 4×4 sul centro della faccia. Vuoti a −0.25°: secondo campione a θ = 0°, 5000 eventi", fontsize=10)
    fig.tight_layout(); fig.savefig(f"{a.o}_tilt.png", dpi=100)
    for x in ax:
        x.set_xlim(-0.4, 3.7); ys = [yy for ln in x.lines for xx, yy in zip(ln.get_xdata(), ln.get_ydata()) if -0.4 <= xx <= 3.7]
        if ys: lo, hi = min(ys), max(ys); pad = 0.15 * (hi - lo or abs(hi) or 1); x.set_ylim(lo - pad, hi + pad)
    fig.suptitle("Zoom θ = 0–3.5° (tilt orizzontale = verticale = θ). Vuoti a −0.25°: secondo campione a θ = 0°, 5000 eventi", fontsize=10)
    fig.savefig(f"{a.o}_tiltzoom.png", dpi=100); plt.close(fig)
    # resolution fits per tilt
    fig, ax = plt.subplots(1, 3, figsize=(17, 4.6)); fits = {}
    for lab, k, c in (("S", "fS_res", "C0"), ("C", "fC_res", "C3"), ("S+C", "SC_res", "C2")):
        ths = sorted(set.intersection(*[set(T[E]) for E in TE if E in T]))
        F = {t: fit_res(TE, [T[E][t][k] for E in TE]) for t in ths}; fits[lab] = F
        ax[0].errorbar(ths, [F[t]["a"] for t in ths], [F[t]["a_err"] for t in ths], marker="o", color=c, label=lab)
        ax[1].errorbar(ths, [F[t]["b"] for t in ths], [F[t]["b_err"] for t in ths], marker="o", color=c, label=lab)
        if len(W0) == 3:
            fw = fit_res(TE, [W0[E][k] for E in TE]); fits.setdefault(lab + "_w0", fw)
            ax[0].errorbar([-0.25], [fw["a"]], [fw["a_err"]], marker="o", mfc="none", color=c, ls="")
            ax[1].errorbar([-0.25], [fw["b"]], [fw["b_err"]], marker="o", mfc="none", color=c, ls="")
    ax[0].set_title("termine stocastico a [%·√GeV]"); ax[1].set_title("termine costante b [%]")
    for x in ax[:2]: x.set_xlabel("tilt [°]"); x.grid(alpha=.3); x.legend(fontsize=8)
    # distributions at 200 GeV, 0 vs 2.5
    for t, c in ((0.0, "C3"), (2.5, "C0"), (10.0, "C2")):
        d = load(os.path.join(a.sim, dict((x, y) for x, y in TILTS)[t], "merged", "sf_E200.root"))
        if d is None: continue
        s = d["AllScintFibers_EnergyDepTotal"] / d["PrimaryParticleEnergy"]; ax[2].hist(100 * s, bins=60, histtype="step", density=True, color=c, label=f"tilt {t:g}°")
    if 200 in W0:
        d = load(os.path.join(a.sim, "sampling_w_tilt_0", "merged", "sf_E200.root")); s = d["AllScintFibers_EnergyDepTotal"] / d["PrimaryParticleEnergy"]
        ax[2].hist(100 * s, bins=60, histtype="step", density=True, color="C3", ls="--", label="tilt 0° (5k ev)")
    ax[2].set_yscale("log"); ax[2].set_xlabel("AllScintFibers_EnergyDepTotal/E₀ [%]"); ax[2].set_title("Distribuzione di S a 200 GeV"); ax[2].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(f"{a.o}_tiltres.png", dpi=100); plt.close(fig)
    OUT["tilt"] = {"scan": {E: {t: T[E][t] for t in T[E]} for E in T}, "w_tilt_0": W0, "ref4x4": REF, "fits": fits}
    # ---- 2026-11-17: log-angle view and critical angle --------------------------------------------
    T0POS = 0.02  # where tilt 0 is drawn on the log axis
    xpos = lambda t: T0POS if t == 0 else t
    pan = [("fS_res", "σ_S/S [%]", 100), ("fC_res", "σ_C/C [%]", 100), ("SC_res", "σ_(S+C)/(S+C) [%]", 100),
           ("rho", "ρ(S, C)", 1), ("fS_skew", "skewness S", 1), ("frac_hi", "eventi con S > 1.5 × mediana [%]", 100),
           ("back", "leakage dal retro ⟨EscapedEnergyd⟩/E₀ [%]", 100), ("fS", "fS / fS(2.5°) − 1 [%]", "rel"), ("fC", "fC / fC(2.5°) − 1 [%]", "rel")]
    fig, ax = plt.subplots(3, 3, figsize=(17, 13)); ax = ax.ravel()
    for E, mk in zip(TE, "os^"):
        if E not in T: continue
        th = sorted(T[E])
        for i, (k, lab, sc) in enumerate(pan):
            v = [T[E][t][k] for t in th]
            if sc == "rel":
                b = T[E].get(2.5, T[E][th[-1]])[k]; y = [100 * (x[0] / b[0] - 1) for x in v]; e = [100 * x[1] / b[0] for x in v]
            else: y = [sc * x[0] for x in v]; e = [sc * x[1] for x in v]
            ax[i].errorbar([xpos(t) for t in th], y, e, marker=mk, label=f"{E} GeV")
    for i, (k, lab, sc) in enumerate(pan):
        x = ax[i]; x.set_xscale("log"); x.set_xlim(0.014, 14); x.set_ylabel(lab); x.grid(alpha=.3, which="both"); x.legend(fontsize=8)
        x.set_xticks([T0POS, 0.05, 0.1, 0.25, 0.5, 1, 2.5, 5, 10]); x.set_xticklabels(["0", "0.05", "0.1", "0.25", "0.5", "1", "2.5", "5", "10"])
        x.set_xlabel("tilt orizzontale = verticale = θ [°], scala log (θ = 0 a sinistra)")
        if k in ("fS_res", "fC_res", "SC_res", "back"): x.set_yscale("log")
        if sc == "rel": x.axhline(0, color="k", lw=.8)
        for g, c in ((GEO["pitch_over_L"], "0.5"), (GEO["d_over_zmax"], "C4"), (GEO["pitch_over_zmax"], "C5")):
            x.axvspan(*g["range"], color=c, alpha=.12, lw=0)
    fig.suptitle("Scansione in tilt, 17 angoli (asse log). Bande: grigio = passo/L del modulo; viola = d_fibra/z_max; marrone = passo/z_max (z_max = massimo dello sciame, 100–215 mm)", fontsize=10)
    fig.tight_layout(); fig.savefig(f"{a.o}_tiltlog.png", dpi=95); plt.close(fig)
    # critical angle: excess variance of S, normalised to its value at the smallest non-zero angle, vs angle
    crit = {}
    fig, ax = plt.subplots(1, 2, figsize=(15, 4.8))
    for E, mk in zip(TE, "os^"):
        if E not in T: continue
        th = [t for t in sorted(T[E]) if t > 0]
        ref = (T[E][5.0]["fS_res"][0] if 5.0 in T[E] else T[E][th[-1]]["fS_res"][0])
        ex = np.array([max(T[E][t]["fS_res"][0] ** 2 - ref ** 2, 1e-12) for t in th]); ex /= ex[0]
        fh = np.array([T[E][t]["frac_hi"][0] for t in th])
        efh = np.array([T[E][t]["frac_hi"][1] for t in th])
        ex0 = (T[E][0.0]["fS_res"][0] ** 2 - ref ** 2) / max(T[E][th[0]]["fS_res"][0] ** 2 - ref ** 2, 1e-12) if 0.0 in T[E] else float("nan")
        ln = ax[0].plot(th, ex, marker=mk, label=f"{E} GeV (a 0°: {ex0:.1f}, fuori scala)")[0]
        ax[0].plot([T0POS], [1.08], marker=r"$\uparrow$", ms=12, color=ln.get_color(), ls="")
        eb = ax[1].errorbar(th, 100 * fh, 100 * efh, marker=mk, label=f"{E} GeV")
        if 0.0 in T[E]: ax[1].errorbar([T0POS], [100 * T[E][0.0]["frac_hi"][0]], [100 * T[E][0.0]["frac_hi"][1]], marker=mk, color=eb[0].get_color(), ls="")
        def cross(xs, ys, lev):  # log-log interpolation of the first crossing below lev
            for j in range(1, len(xs)):
                if ys[j] <= lev < ys[j - 1]:
                    f = (np.log(lev) - np.log(ys[j - 1])) / (np.log(ys[j]) - np.log(ys[j - 1])); return float(np.exp(np.log(xs[j - 1]) + f * (np.log(xs[j]) - np.log(xs[j - 1]))))
            return None
        f0 = max(fh[0], 1e-9)
        crit[E] = {"theta_half_var": cross(th, ex, 0.5), "theta_tenth_var": cross(th, ex, 0.1),
                   "theta_half_frac": cross(th, np.maximum(fh, 1e-6) / f0, 0.5), "theta_tenth_frac": cross(th, np.maximum(fh, 1e-6) / f0, 0.1),
                   "zmax_mm": GEO["zmax"].get(E)}
    ax[0].set_ylabel("(σ_S² − σ_S²(5°)) / valore a 0.05°  (scala lineare)"); ax[0].set_title("Eccesso di varianza di S dovuto al channeling"); ax[0].set_ylim(-0.05, 1.1)
    ax[1].set_ylabel("eventi con S > 1.5 × mediana [%]  (scala lineare)"); ax[1].set_title("Frazione di eventi 'in fibra'"); ax[1].set_ylim(bottom=-0.3)
    for x in ax:
        x.set_xscale("log"); x.set_xlabel("tilt orizzontale = verticale = θ [°] (scala log; θ = 0 a sinistra della linea tratteggiata)"); x.grid(alpha=.3, which="both"); x.legend(fontsize=8)
        x.set_xlim(0.014, 14); x.axvline(0.03, color="k", lw=.8, ls=(0, (2, 2)))
        x.set_xticks([T0POS, 0.05, 0.1, 0.25, 0.5, 1, 2.5, 5, 10]); x.set_xticklabels(["0", "0.05", "0.1", "0.25", "0.5", "1", "2.5", "5", "10"])
        for g, c, l in ((GEO["pitch_over_L"], "0.5", "passo/L"), (GEO["d_over_zmax"], "C4", "d/z_max"), (GEO["pitch_over_zmax"], "C5", "passo/z_max"), (GEO["d_over_X0"], "C2", "d/X0")):
            x.axvspan(*g["range"], color=c, alpha=.15, lw=0, label=l)
    ax[0].axhline(0.5, color="k", lw=.6, ls="--"); ax[0].axhline(0.1, color="k", lw=.6, ls=":")
    ax[0].legend(fontsize=8); fig.tight_layout(); fig.savefig(f"{a.o}_tiltcrit.png", dpi=100); plt.close(fig)
    OUT["tilt"]["critical"] = crit; OUT["tilt"]["geometry"] = GEO


# ---------------------------------------------------------------- 3. longitudinal profile
edges = np.concatenate([[-50, 0], np.arange(10, 501, 10), np.arange(550, 2501, 50), [2600]])  # 92 slices
LE = [2, 6, 20, 60, 200]; L = {}
for E in LE:
    d = load(os.path.join(a.sim, "sampling_long", "merged", f"sf_E{E}.root"), BR + ["VecSliceS", "VecSliceC", "VecSliceAbs"])
    if d is None: continue
    e0 = d["PrimaryParticleEnergy"][:, None]
    S = np.stack(d["VecSliceS"]) / e0; C = np.stack(d["VecSliceC"]) / e0; A = np.stack(d["VecSliceAbs"]) / e0
    L[E] = dict(n=len(e0), S=S.mean(0), C=C.mean(0), A=A.mean(0), Se=S.std(0) / np.sqrt(len(e0)), Ce=C.std(0) / np.sqrt(len(e0)),
                tot=(S + C + A).mean(0), cumtot=np.cumsum((S + C + A).mean(0)))
if L:
    z = 0.5 * (edges[1:] + edges[:-1]); w = np.diff(edges); inside = slice(1, 91)
    fig, ax = plt.subplots(2, 3, figsize=(17, 9)); ax = ax.ravel(); o = {"E": list(L), "edges": edges.tolist()}
    for i, E in enumerate(L):
        c = f"C{i}"; l = L[E]
        ax[0].step(z[inside], (l["tot"] / w)[inside], where="mid", color=c, label=f"{E} GeV")
        tot = l["S"] + l["C"] + l["A"]; ok = tot > 1e-5
        loc = np.where(ok, l["S"] / np.where(ok, tot, 1), np.nan); locc = np.where(ok, l["C"] / np.where(ok, tot, 1), np.nan)
        m = ok.copy(); m[0] = m[91] = False
        ax[1].plot(z[m], 100 * loc[m], marker=".", ls="-", color=c, label=f"{E} GeV")
        ax[2].plot(z[m], 100 * locc[m], marker=".", ls="-", color=c, label=f"{E} GeV")
        cs = np.where(l["S"] > 1e-6, l["C"] / np.where(l["S"] > 1e-6, l["S"], 1), np.nan)
        ax[3].plot(z[m], cs[m], marker=".", ls="-", color=c, label=f"{E} GeV")
        ax[4].plot(edges[1:], 100 * l["cumtot"], color=c, label=f"{E} GeV")
        zmax = z[inside][np.argmax((l["tot"] / w)[inside])]
        # energy-weighted depth (inside calo)
        zm = float((z[inside] * l["tot"][inside]).sum() / l["tot"][inside].sum())
        o[str(E)] = dict(n=int(l["n"]), zmax=float(zmax), zmean=zm, S=l["S"].tolist(), C=l["C"].tolist(), A=l["A"].tolist(),
                         upstream=float(l["tot"][0]), behind=float(l["tot"][91]),
                         fS_first100=float(l["S"][1:11].sum() / (l["S"] + l["C"] + l["A"])[1:11].sum()),
                         fS_100_500=float(l["S"][11:51].sum() / (l["S"] + l["C"] + l["A"])[11:51].sum()),
                         fC_first100=float(l["C"][1:11].sum() / (l["S"] + l["C"] + l["A"])[1:11].sum()),
                         fC_100_500=float(l["C"][11:51].sum() / (l["S"] + l["C"] + l["A"])[11:51].sum()))
    ax[0].set_yscale("log"); ax[0].set_ylabel("dE/dz / E₀ [1/mm]"); ax[0].set_title("Profilo longitudinale (S + C + resto)")
    ax[1].set_ylabel("S / (S+C+resto) per fetta [%]"); ax[1].set_title("Sampling fraction locale, fibre S")
    ax[2].set_ylabel("C / (S+C+resto) per fetta [%]"); ax[2].set_title("Sampling fraction locale, fibre C")
    ax[3].set_ylabel("C/S per fetta"); ax[3].set_title("C/S locale")
    ax[4].set_ylabel("frazione cumulativa di E₀ [%]"); ax[4].set_title("Containment cumulativo vs profondità"); ax[4].set_ylim(80, 100.5)
    for x in ax[:5]: x.set_xscale("symlog", linthresh=10); x.set_xlabel("profondità dalla faccia [mm]"); x.grid(alpha=.3); x.legend(fontsize=8)
    for x in ax[1:4]: x.set_xlim(0, 1000)
    # summary: local fS in depth bands vs E
    Es_ = list(L)
    ax[5].plot(Es_, [100 * o[str(E)]["fS_first100"] for E in Es_], "o-", color="C0", label="S, 0–100 mm")
    ax[5].plot(Es_, [100 * o[str(E)]["fS_100_500"] for E in Es_], "o--", color="C0", label="S, 100–500 mm")
    ax[5].plot(Es_, [100 * o[str(E)]["fC_first100"] for E in Es_], "s-", color="C3", label="C, 0–100 mm")
    ax[5].plot(Es_, [100 * o[str(E)]["fC_100_500"] for E in Es_], "s--", color="C3", label="C, 100–500 mm")
    ax[5].set_xscale("log"); ax[5].set_xlabel("E₀ [GeV]"); ax[5].set_ylabel("[%]"); ax[5].set_title("Sampling fraction per intervallo di profondità")
    ax[5].grid(alpha=.3); ax[5].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(f"{a.o}_long.png", dpi=100); plt.close(fig); OUT["long"] = o


def conv(x):
    if isinstance(x, dict): return {str(k): conv(v) for k, v in x.items()}
    if isinstance(x, (tuple, list)): return [conv(v) for v in x]
    if isinstance(x, np.ndarray): return conv(x.tolist())
    if isinstance(x, (np.floating, np.integer)): return x.item()
    return x


json.dump(conv(OUT), open(f"{a.o}_extra.json", "w"), indent=1)
if "4x4" in OUT:
    o = OUT["4x4"]
    for k in ("fS", "fC"): print("4x4", k, "fit lnE: %+.3f±%.3f %%/decade chi2 %.1f/%d" % (o["fit_" + k]["rel_per_decade"], o["fit_" + k]["rel_per_decade_err"], o["fit_" + k]["chi2"], o["fit_" + k]["ndf"]))
    for l, F in o["res"].items(): print("4x4 res", l, "%.2f±%.2f %%/sqrtE (+) %.3f±%.3f %%" % (F["a"], F["a_err"], F["b"], F["b_err"]))
if "tilt" in OUT:
    for E in TE:
        for t, r in sorted(T.get(E, {}).items()):
            print(f"tilt {t:5.3f} E {E:3d} n {r['n']} fS {100*r['fS'][0]:.3f}±{100*r['fS'][1]:.3f} fC {100*r['fC'][0]:.3f}±{100*r['fC'][1]:.3f} cont {100*r['cont'][0]:.2f} "
                  f"resS {100*r['fS_res'][0]:.2f}±{100*r['fS_res'][1]:.2f} resC {100*r['fC_res'][0]:.2f} resSC {100*r['SC_res'][0]:.2f} rho {r['rho'][0]:+.3f}±{r['rho'][1]:.3f} skS {r['fS_skew'][0]:+.2f}±{r['fS_skew'][1]:.2f} skC {r['fC_skew'][0]:+.2f} fhi {100*r['frac_hi'][0]:.2f}% back {100*r.get('back',[0])[0]:.3f}%")
        if E in W0:
            r = W0[E]; print(f"w_tilt0  E {E:3d} n {r['n']} fS {100*r['fS'][0]:.3f}±{100*r['fS'][1]:.3f} fC {100*r['fC'][0]:.3f} cont {100*r['cont'][0]:.2f} resS {100*r['fS_res'][0]:.2f} resSC {100*r['SC_res'][0]:.2f} rho {r['rho'][0]:+.3f} skS {r['fS_skew'][0]:+.2f}")
    for l, F in OUT["tilt"]["fits"].items():
        if isinstance(F, dict) and "a" in F: print("tiltfit", l, "a %.1f±%.1f b %.2f±%.2f" % (F["a"], F["a_err"], F["b"], F["b_err"]))
        else:
            for t, f in F.items(): print("tiltfit", l, t, "a %.1f±%.1f b %.2f±%.2f" % (f["a"], f["a_err"], f["b"], f["b_err"]))
if "long" in OUT:
    for E in OUT["long"]["E"]:
        v = OUT["long"][str(E)]
        print(f"long E {E} n {v['n']} zmax {v['zmax']:.0f} zmean {v['zmean']:.0f} upstream {100*v['upstream']:.3f}% behind {100*v['behind']:.3f}% fS 0-100 {100*v['fS_first100']:.3f} 100-500 {100*v['fS_100_500']:.3f} fC 0-100 {100*v['fC_first100']:.3f} 100-500 {100*v['fC_100_500']:.3f}")

if "tilt" in OUT and "critical" in OUT["tilt"]:
    for E, c in OUT["tilt"]["critical"].items(): print("crit", E, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in c.items()})
    for k, g in OUT["tilt"]["geometry"].items():
        if k != "zmax": print("geo", k, "%.3f-%.3f deg" % tuple(g["range"]))
