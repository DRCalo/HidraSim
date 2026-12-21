#!/usr/bin/env python3
"""Signal (p.e.) instead of deposited energy (2026-11-18).
S signal: Birks-corrected (kB = 0.126 mm/MeV), Poisson(9.5 p.e./MeV), attenuated (lambda_S = 3.67 m) -> NofPMTScinDet + NofSiPMScinDet.
C signal: optical Cherenkov photons trapped by total internal reflection, Poisson(0.153) p.e. each, attenuated (lambda_C = 3.81 m)
          -> NofPMTCherDet + NofSiPMCherDet.
  <o>_signal.png   4x4 (tilt 2.5): p.e./GeV, linearity vs 20 GeV (p.e. vs deposited energy), C/S, resolution, rho(S,C)
  <o>_sigtilt.png  tilt scan: light per deposited energy (S, C) and resolution in p.e. vs tilt
  <o>_signal.json
Usage: sf_signal.py --sim <sim dir> --ref4x4 <dir with merged 4x4 sf_E*.root> -o s
"""
import argparse, glob, json, os, re
import numpy as np, uproot, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt

ap = argparse.ArgumentParser(); ap.add_argument("--sim", required=True); ap.add_argument("--ref4x4", required=True); ap.add_argument("-o", default="s")
a = ap.parse_args()
BR = ["AllScintFibers_EnergyDepTotal", "AllCherFibers_EnergyDepTotal", "NofPMTScinDet", "NofSiPMScinDet", "NofPMTCherDet", "NofSiPMCherDet", "PrimaryParticleEnergy"]


def load(f):
    if not os.path.exists(f): return None
    with open(f, "rb") as source, uproot.open(source) as root_file:
        d = root_file["DREMTubesout"].arrays(BR, library="np")
    E = d["PrimaryParticleEnergy"] / 1000.
    return dict(E=E, Sd=d["AllScintFibers_EnergyDepTotal"] / 1000., Cd=d["AllCherFibers_EnergyDepTotal"] / 1000.,
                Sp=d["NofPMTScinDet"] + d["NofSiPMScinDet"], Cp=d["NofPMTCherDet"] + d["NofSiPMCherDet"])


def mres(v):
    n = len(v); m, s = v.mean(), v.std(ddof=1)
    return [float(m), float(s / np.sqrt(n))], [float(s / m), float(s / m / np.sqrt(2 * (n - 1)))]


def stats(d):
    n = len(d["E"]); r = {"n": n}
    for k in ("Sd", "Cd", "Sp", "Cp"):
        r[k], r[k + "_res"] = mres(d[k] / d["E"])
    for t, (s, c) in (("d", ("Sd", "Cd")), ("p", ("Sp", "Cp"))):
        x, y = d[s] / d[s].mean(), d[c] / d[c].mean()
        _, r["SC" + t + "_res"] = mres((x + y) / 2)
        rho = float(np.corrcoef(d[s], d[c])[0, 1]); r["rho" + t] = [rho, float((1 - rho ** 2) / np.sqrt(n - 1))]
    for k in ("S", "C"):  # light per deposited energy [p.e./GeV deposited]
        r[k + "_ly"] = mres(d[k + "p"] / d[k + "d"])[0]
    return r


def fit_res(Es, res):
    Es = np.asarray(Es, float); y = np.array([v[0] for v in res]) ** 2; ey = 2 * np.array([v[0] * v[1] for v in res])
    A = np.vstack([1 / Es, np.ones_like(Es)]).T / ey[:, None]; p, *_ = np.linalg.lstsq(A, y / ey, rcond=None)
    cov = np.linalg.inv(A.T @ A); a_, b_ = np.sqrt(max(p[0], 0)), np.sqrt(max(p[1], 0))
    return {"a": 100 * a_, "a_err": 100 * np.sqrt(cov[0, 0]) / (2 * a_) if a_ else float("nan"),
            "b": 100 * b_, "b_err": 100 * np.sqrt(cov[1, 1]) / (2 * b_) if b_ else 100 * np.sqrt(np.sqrt(cov[1, 1]))}


OUT = {}
files = sorted(glob.glob(os.path.join(a.ref4x4, "sf_E*.root")), key=lambda f: float(re.search(r"sf_E([\d.]+)\.root", f).group(1)))
R = {}
for f in files:
    d = load(f)
    if d is not None: R[float(re.search(r"sf_E([\d.]+)\.root", f).group(1))] = stats(d)
Es = sorted(R)
if Es:
    o = {"E": Es, "n": [R[E]["n"] for E in Es], "res": {}}
    fig, ax = plt.subplots(2, 3, figsize=(17, 9)); ax = ax.ravel()
    for k, c, lab in (("Sp", "C0", "S"), ("Cp", "C3", "C")):
        ax[0].errorbar(Es, [R[E][k][0] for E in Es], [R[E][k][1] for E in Es], marker="o", color=c, label=f"{lab} [p.e./GeV]")
        o[k] = [R[E][k] for E in Es]
    ax[0].set_yscale("log"); ax[0].set_title("Segnale per GeV di energia del fascio")
    for k, c, lab, ls in (("Sp", "C0", "S p.e.", "-"), ("Cp", "C3", "C p.e.", "-"), ("Sd", "C0", "S energia dep.", ":"), ("Cd", "C3", "C energia dep.", ":")):
        r20 = R[20.0][k] if 20.0 in R else R[Es[len(Es) // 2]][k]
        ax[1].errorbar(Es, [1000 * (R[E][k][0] / r20[0] - 1) for E in Es], [1000 * np.hypot(R[E][k][1] / r20[0], r20[1] / r20[0] if E != 20.0 else 0) for E in Es],
                       marker="o" if ls == "-" else ".", ls=ls, color=c, label=lab)
        o["lin_" + k] = [1000 * (R[E][k][0] / r20[0] - 1) for E in Es]
    ax[1].axhline(0, color="k", lw=.6); ax[1].set_ylabel("‰"); ax[1].set_title("Linearità: f(E)/f(20 GeV) − 1")
    for t, c, lab in (("p", "C2", "p.e."), ("d", "0.4", "energia dep.")):
        S, C = ("Sp", "Cp") if t == "p" else ("Sd", "Cd")
        cs = [R[E][C][0] / R[E][S][0] / (R[20.0][C][0] / R[20.0][S][0]) - 1 for E in Es]
        ax[2].plot(Es, [1000 * v for v in cs], marker="o", color=c, label=f"{lab}"); o["CS_" + t] = [R[E][C][0] / R[E][S][0] for E in Es]
    ax[2].axhline(0, color="k", lw=.6); ax[2].set_ylabel("(C/S)(E) / (C/S)(20 GeV) − 1 [‰]"); ax[2].set_title("Rapporto C/S, normalizzato a 20 GeV")
    for k, c, lab, mk in (("Sp", "C0", "S", "o"), ("Cp", "C3", "C", "s"), ("SCp", "C2", "S+C", "^")):
        v = [R[E][k + "_res"] for E in Es]; F = fit_res(Es, v); o["res"][lab + "_pe"] = F
        ax[3].errorbar(1 / np.sqrt(Es), [100 * x[0] for x in v], [100 * x[1] for x in v], marker=mk, ls="", color=c, label=f"{lab} p.e.: {F['a']:.1f}%/√E ⊕ {F['b']:.2f}%")
        xx = np.linspace(0, 1, 50); ax[3].plot(xx, np.sqrt((F["a"] * xx) ** 2 + F["b"] ** 2), color=c, lw=1)
        kd = {"Sp": "Sd", "Cp": "Cd", "SCp": "SCd"}[k]; Fd = fit_res(Es, [R[E][kd + "_res"] for E in Es]); o["res"][lab + "_dep"] = Fd
        ax[3].plot(xx, np.sqrt((Fd["a"] * xx) ** 2 + Fd["b"] ** 2), color=c, lw=1, ls=":")
    ax[3].set_xlabel("1/√E [GeV^-½]"); ax[3].set_ylabel("σ/media [%]"); ax[3].set_title("Risoluzione: p.e. (punti, linea piena) e energia depositata (puntinato)")
    # photostatistics: (sigma_pe^2 - sigma_dep^2) vs 1/<N_pe>
    for k, kd, c, lab in (("Sp", "Sd", "C0", "S"), ("Cp", "Cd", "C3", "C")):
        npe = np.array([R[E][k][0] * E for E in Es]); ex = np.array([R[E][k + "_res"][0] ** 2 - R[E][kd + "_res"][0] ** 2 for E in Es])
        ax[4].plot(1 / npe, ex, marker="o", ls="", color=c, label=f"{lab}"); xx = np.geomspace((1 / npe).min(), (1 / npe).max(), 20); ax[4].plot(xx, xx, color=c, lw=.8, ls="--")
        o["photostat_" + lab] = {"npe": npe.tolist(), "excess_var": ex.tolist()}
    ax[4].set_xscale("log"); ax[4].set_yscale("log"); ax[4].set_xlabel("1 / ⟨N p.e.⟩"); ax[4].set_ylabel("σ²_p.e. − σ²_dep (relativi)")
    ax[4].set_title("Termine di fotostatistica (tratteggio: Poisson puro)")
    for t, c, lab in (("p", "C2", "p.e."), ("d", "0.4", "energia dep.")):
        ax[5].errorbar(Es, [R[E]["rho" + t][0] for E in Es], [R[E]["rho" + t][1] for E in Es], marker="o", color=c, label=lab)
    ax[5].set_title("ρ(S, C) evento per evento"); o["rho_p"] = [R[E]["rhop"] for E in Es]; o["rho_d"] = [R[E]["rhod"] for E in Es]
    for i, x in enumerate(ax):
        if i not in (3, 4): x.set_xscale("log"); x.set_xlabel("E₀ [GeV]")
        x.grid(alpha=.3, which="both"); x.legend(fontsize=8)
    fig.suptitle("Segnale in p.e. (S con Birks e attenuazione; C = fotoni Cherenkov intrappolati) contro energia depositata. Fascio 4×4, tilt orizzontale = verticale = 2.5°", fontsize=10)
    fig.tight_layout(); fig.savefig(f"{a.o}_signal.png", dpi=100); plt.close(fig); OUT["4x4"] = o

# tilt scan
TT = [(0.0, "sampling_tilt_0"), (1.0, "sampling_tilt_1"), (2.5, "sampling_tilt_2p5"), (5.0, "sampling_tilt_5"), (10.0, "sampling_tilt_10")]
for t in ("0p05", "0p1", "0p25", "0p375", "0p5", "0p625", "0p75", "0p875", "1p5", "2", "3p5", "7"):
    if os.path.isdir(os.path.join(a.sim, "sampling_tiltf_" + t, "merged")): TT.append((float(t.replace("p", ".")), "sampling_tiltf_" + t))
TT.sort(); TE = [3, 20, 200]; T = {}
for th, tag in TT:
    for E in TE:
        d = load(os.path.join(a.sim, tag, "merged", f"sf_E{E}.root"))
        if d is not None: T.setdefault(E, {})[th] = stats(d)
if T:
    pan = [("S_ly", "luce S per GeV depositato / valore a 2.5° − 1 [%]", "rel"), ("C_ly", "luce C per GeV depositato / valore a 2.5° − 1 [%]", "rel"),
           ("Sp_res", "σ/media S p.e. [%]", 100), ("Cp_res", "σ/media C p.e. [%]", 100), ("SCp_res", "σ/media (S+C) p.e. [%]", 100), ("rhop", "ρ(S, C) in p.e.", 1)]
    fig, ax = plt.subplots(2, 3, figsize=(17, 9)); ax = ax.ravel()
    xp = lambda t: 0.02 if t == 0 else t
    for E, mk in zip(TE, "os^"):
        if E not in T: continue
        th = sorted(T[E])
        for i, (k, lab, sc) in enumerate(pan):
            v = [T[E][t][k] for t in th]
            if sc == "rel":
                b = T[E].get(2.5, T[E][th[-1]])[k]; y = [100 * (x[0] / b[0] - 1) for x in v]; e = [100 * x[1] / b[0] for x in v]
            else: y = [sc * x[0] for x in v]; e = [sc * x[1] for x in v]
            ax[i].errorbar([xp(t) for t in th], y, e, marker=mk, label=f"{E} GeV")
    for i, (k, lab, sc) in enumerate(pan):
        x = ax[i]; x.set_xscale("log"); x.set_xlim(0.014, 14); x.set_ylabel(lab); x.grid(alpha=.3, which="both"); x.legend(fontsize=8)
        x.set_xticks([0.02, 0.05, 0.1, 0.25, 0.5, 1, 2.5, 5, 10]); x.set_xticklabels(["0", "0.05", "0.1", "0.25", "0.5", "1", "2.5", "5", "10"])
        x.set_xlabel("tilt orizzontale = verticale = θ [°] (θ = 0 a sinistra)")
        if k.endswith("_res"): x.set_yscale("log")
        if sc == "rel": x.axhline(0, color="k", lw=.6)
    fig.suptitle("Segnale in p.e. contro tilt: fascio 4×4 sul centro della faccia, 0° = fascio parallelo alle fibre", fontsize=10)
    fig.tight_layout(); fig.savefig(f"{a.o}_sigtilt.png", dpi=100); plt.close(fig)
    OUT["tilt"] = {str(E): {str(t): T[E][t] for t in T[E]} for E in T}

json.dump(OUT, open(f"{a.o}_signal.json", "w"), indent=1, default=float)
if "4x4" in OUT:
    o = OUT["4x4"]
    for E, s, c, cs in zip(o["E"], o["Sp"], o["Cp"], o["CS_p"]): print(f"4x4 E {E:g} Spe/GeV {s[0]:.2f}±{s[1]:.2f} Cpe/GeV {c[0]:.3f}±{c[1]:.3f} C/S {cs:.4f}")
    print("lin S pe", " ".join(f"{E:g}:{v:+.2f}" for E, v in zip(o["E"], o["lin_Sp"])))
    print("lin C pe", " ".join(f"{E:g}:{v:+.2f}" for E, v in zip(o["E"], o["lin_Cp"])))
    print("lin S dep", " ".join(f"{E:g}:{v:+.2f}" for E, v in zip(o["E"], o["lin_Sd"])))
    print("lin C dep", " ".join(f"{E:g}:{v:+.2f}" for E, v in zip(o["E"], o["lin_Cd"])))
    for k, F in o["res"].items(): print("res", k, "%.2f±%.2f (+) %.3f±%.3f" % (F["a"], F["a_err"], F["b"], F["b_err"]))
    print("rho pe", " ".join(f"{E:g}:{v[0]:+.3f}" for E, v in zip(o["E"], o["rho_p"])))
if "tilt" in OUT:
    for E, d in OUT["tilt"].items():
        for t, r in sorted(d.items(), key=lambda x: float(x[0])):
            print(f"tilt {float(t):6.3f} E {E:>3} S_ly {r['S_ly'][0]:.1f} C_ly {r['C_ly'][0]:.2f} resSpe {100*r['Sp_res'][0]:.2f} resCpe {100*r['Cp_res'][0]:.2f} resSCpe {100*r['SCp_res'][0]:.2f} rhop {r['rhop'][0]:+.3f}")
