#!/usr/bin/env python3
"""Weekend scans of the sampling-fraction study (sampling_w_* runs, closed 2026-11-16).
  <o>_cut.png       production-cut convergence at 20 GeV (setCut 0.001-1 mm, + FTFP_BERT_EMZ at 0.01 mm)
  <o>_cell.png      fibre-cell scan with a 0.2 mm spot (dy 0-2.89 mm, dx 0.5/1 mm), 20 and 200 GeV
  <o>_tilt.png      tilt 0/0 vs 2.5/2.5 (4x4 beam), 3/20/200 GeV
  <o>_particle.png  e+ vs e- vs gamma (4x4, tilt 2.5), 3/20/200 GeV
  <o>_g4.png        4x4 beam: G4 11.3.1 / G4 11.2.2
  <o>_weekend.json  all numbers
Usage: sf_weekend.py --sim <sim dir> --ref4x4 <dir with merged 4x4 sf_E*.root> -o w
"""
import argparse, json, os, re
import numpy as np, uproot, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument("--sim", required=True); ap.add_argument("--g4113", default="sampling_w_4x4_g4113"); ap.add_argument("--ref4x4", required=True); ap.add_argument("-o", default="w")
a = ap.parse_args()
BR = ["AllScintFibers_EnergyDepTotal", "AllCherFibers_EnergyDepTotal", "EnergyDepCalo", "PrimaryParticleEnergy"]
OUT = {}


def st(f):
    if not os.path.exists(f): return None
    with open(f, "rb") as source, uproot.open(source) as root_file:
        d = root_file["DREMTubesout"].arrays(BR, library="np")
    e0 = d["PrimaryParticleEnergy"]; n = len(e0)
    r = {"n": n}
    for k, v in (("fS", d["AllScintFibers_EnergyDepTotal"] / e0), ("fC", d["AllCherFibers_EnergyDepTotal"] / e0), ("cont", d["EnergyDepCalo"] / e0)):
        m, s = v.mean(), v.std(ddof=1)
        r[k] = (m, s / np.sqrt(n)); r[k + "_res"] = (s / m, s / m / np.sqrt(2 * (n - 1)))
    return r


def run(tag, E): return st(os.path.join(tag, f"sf_E{E}.root") if tag.startswith("/") else os.path.join(a.sim, tag, "merged", f"sf_E{E}.root"))
def note(tag):
    try: return json.load(open(os.path.join(a.sim, tag, "run_info.json"))).get("note", "")
    except Exception: return ""
def ratio(x, y):  # x/y with error
    return x[0] / y[0], x[0] / y[0] * np.hypot(x[1] / x[0], y[1] / y[0])
def ref4(E): return st(os.path.join(a.ref4x4, f"sf_E{E}.root"))


# 1. cut convergence
cuts = [("0p001", 0.001), ("0p01", 0.01), ("0p03", 0.03), ("0p1", 0.1), ("0p3", 0.3), ("0p7", 0.7), ("1p0", 1.0)]
R = {c: run(f"sampling_w_cut_{t}", 20) for t, c in cuts}; R = {c: r for c, r in R.items() if r}
emz = run("sampling_w_cut_emz0p01", 20)
fig, ax = plt.subplots(1, 3, figsize=(17, 4.5)); OUT["cut"] = {}
if R:
    base = R.get(1.0) or R[max(R)]
    for i, k in enumerate(("fS", "fC")):
        xs = sorted(R); rr = [ratio(R[c][k], base[k]) for c in xs]
        ax[i].errorbar(xs, [100 * (x[0] - 1) for x in rr], [100 * x[1] for x in rr], marker="o", label="FTFP_BERT")
        if emz:
            q = ratio(emz[k], base[k]); ax[i].errorbar([0.01], [100 * (q[0] - 1)], [100 * q[1]], marker="*", ms=12, color="C3", ls="", label="FTFP_BERT_EMZ, 0.01 mm")
        ax[i].set_title(f"{k} vs production cut, 20 GeV (rel. to 1 mm = default)"); ax[i].set_ylabel("Δ [%]")
    for k, mk in (("fS", "o"), ("fC", "s")):
        xs = sorted(R); ax[2].errorbar(xs, [100 * R[c][k + "_res"][0] for c in xs], [100 * R[c][k + "_res"][1] for c in xs], marker=mk, label=k)
        if emz: ax[2].errorbar([0.01], [100 * emz[k + "_res"][0]], [100 * emz[k + "_res"][1]], marker="*", ms=12, ls="", color="C3")
    ax[2].set_title("resolution σ/mean at 20 GeV"); ax[2].set_ylabel("[%]")
    for x in ax: x.set_xscale("log"); x.set_xlabel("production cut [mm]"); x.grid(alpha=.3); x.legend(fontsize=8)
    for i in (0, 1): ax[i].axhline(0, color="k", lw=.8)
    OUT["cut"] = {str(c): {k: R[c][k] for k in ("n", "fS", "fC", "fS_res", "fC_res")} for c in R}
    if emz: OUT["cut"]["emz0.01"] = {k: emz[k] for k in ("n", "fS", "fC", "fS_res", "fC_res")}
fig.tight_layout(); fig.savefig(f"{a.o}_cut.png", dpi=105); plt.close(fig)

# 2. fibre-cell scan
fig, ax = plt.subplots(1, 2, figsize=(13, 4.5)); OUT["cell"] = {}
for E, ls in ((20, "-"), (200, "--")):
    pts = []
    for t in [f"sampling_w_cell_y{i}" for i in range(6)] + ["sampling_w_cell_x1", "sampling_w_cell_x2"]:
        r = run(t, E)
        if not r: continue
        m = re.search(r"d([xy])=([\d.]+) mm", note(t)); ax_, off = (m.group(1), float(m.group(2))) if m else ("?", np.nan)
        pts.append((ax_, off, r)); OUT["cell"].setdefault(E, {})[t] = dict(axis=ax_, offset=off, fS=r["fS"], fC=r["fC"], n=r["n"])
    if not pts: continue
    mean = {k: np.mean([p[2][k][0] for p in pts]) for k in ("fS", "fC")}
    for i, k in enumerate(("fS", "fC")):
        for axn, mk, c in (("y", "o", "C0"), ("x", "s", "C3")):
            pp = sorted([p for p in pts if p[0] == axn], key=lambda p: p[1])
            if axn == "x":  # x scan starts from the y0 point
                pp = [p for p in pts if p[0] == "y" and p[1] == 0] + pp
            ax[i].errorbar([p[1] for p in pp], [100 * (p[2][k][0] / mean[k] - 1) for p in pp], [100 * p[2][k][1] / mean[k] for p in pp],
                           marker=mk, ls=ls, color=c, label=f"{axn} scan, {E} GeV")
for i, k in enumerate(("fS", "fC")):
    ax[i].set_title(f"{k} vs spot offset in the fibre cell (0.2 mm spot)"); ax[i].set_xlabel("offset from point-beam position [mm]")
    ax[i].set_ylabel("rel. to scan mean [%]"); ax[i].axhline(0, color="k", lw=.8); ax[i].grid(alpha=.3); ax[i].legend(fontsize=8)
fig.tight_layout(); fig.savefig(f"{a.o}_cell.png", dpi=105); plt.close(fig)


# 3./4./5. ratio plots against the 4x4 e+ reference (tilt 2.5, G4 11.2.2)
def ratio_plot(fname, title, series, Es):
    fig, ax = plt.subplots(1, 3, figsize=(17, 4.5)); res = {}
    for j, (lab, tag) in enumerate(series):
        for i, k in enumerate(("fS", "fC", "cont")):
            xs, ys, es = [], [], []
            for E in Es:
                r, b = run(tag, E), ref4(E)
                if not (r and b): continue
                q = ratio(r[k], b[k]); xs.append(E); ys.append(100 * (q[0] - 1)); es.append(100 * q[1])
                res.setdefault(lab, {}).setdefault(k, {})[E] = q
            ax[i].errorbar(np.array(xs) * (1 + .04 * j), ys, es, marker="os^D"[j % 4], ls="-", label=lab)
    for i, k in enumerate(("fS", "fC", "E_dep/E0")):
        ax[i].set_xscale("log"); ax[i].axhline(0, color="k", lw=.8); ax[i].grid(alpha=.3); ax[i].legend(fontsize=8)
        ax[i].set_xlabel("E₀ [GeV]"); ax[i].set_ylabel("Δ vs e+ 4×4, tilt or. = vert. = 2.5°, G4 11.2.2 [%]"); ax[i].set_title(f"{k}: {title}")
    fig.tight_layout(); fig.savefig(fname, dpi=105); plt.close(fig); return res


OUT["tilt"] = ratio_plot(f"{a.o}_tilt.png", "tilt or. = vert. = 0° vs 2.5°", [("tilt orizzontale = verticale = 0°", "sampling_w_tilt_0")], [3, 20, 200])
OUT["particle"] = ratio_plot(f"{a.o}_particle.png", "particle type", [("e−", "sampling_w_eminus"), ("γ", "sampling_w_gamma")], [3, 20, 200])
OUT["g4"] = ratio_plot(f"{a.o}_g4.png", "G4 11.3.1 / 11.2.2, 4x4 beam", [("G4 11.3.1", a.g4113)], [2, 6, 20, 60, 200])


def conv(o):
    if isinstance(o, dict): return {str(k): conv(v) for k, v in o.items()}
    if isinstance(o, (tuple, list)): return [conv(v) for v in o]
    if isinstance(o, (np.floating, np.integer)): return o.item()
    return o
json.dump(conv(OUT), open(f"{a.o}_weekend.json", "w"), indent=1)
for sec in ("tilt", "particle", "g4"):
    for lab, d in OUT[sec].items():
        for k, v in d.items():
            print(sec, lab, k, " ".join(f"{E}:{100*(q[0]-1):+.2f}±{100*q[1]:.2f}%" for E, q in v.items()))
for c, v in OUT["cut"].items():
    print("cut", c, "n", v["n"], "fS %.5f±%.5f" % tuple(v["fS"]), "fC %.5f±%.5f" % tuple(v["fC"]), "resS %.3f%%" % (100 * v["fS_res"][0]))
for E, d in OUT["cell"].items():
    for t, v in d.items(): print("cell", E, t, v["axis"], v["offset"], "fS %.5f±%.5f" % tuple(v["fS"]), "fC %.5f±%.5f" % tuple(v["fC"]))
