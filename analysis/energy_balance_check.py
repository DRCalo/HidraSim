#!/usr/bin/env python3
"""Check the per-event energy balance of a HidraSim output file.

EnergyDepCalo + PSEnergy + sum(VecLeakCounter) + sum(EBal_*)
    = PrimaryParticleEnergy + m_extra   (m_extra = A - K, see AvailableEnergy
      in src/DREMTubesEventAction.cc: 2 m_e for e+, mass for mesons/muons)

Usage: python3 energy_balance_check.py file.root [--tol 1e-5] [--mextra PDG=MeV ...]
Needs uproot and numpy. Assumes one primary particle per event.
Exit code 1 if an event does not close within the tolerance, if a residual
is not finite, or if m_extra is unknown for a primary (give it with --mextra).
"""
import argparse
import sys

import numpy as np
import uproot

# PDG masses (MeV)
M_E, M_P, M_N = 0.51099895, 938.27208816, 939.56542052
M_MU, M_TAU = 105.6583755, 1776.86
M_PI, M_PI0, M_K, M_K0 = 139.57039, 134.9768, 493.677, 497.611
M_LAMBDA, M_SIGMAP, M_SIGMA0, M_SIGMAM = 1115.683, 1189.37, 1192.642, 1197.449
M_XI0, M_XIM, M_OMEGAM = 1314.86, 1321.71, 1672.45
HYPERONS = {3122: M_LAMBDA, 3222: M_SIGMAP, 3212: M_SIGMA0, 3112: M_SIGMAM,
            3322: M_XI0, 3312: M_XIM, 3334: M_OMEGAM}

# m_extra = A - K, by PDG code (MeV), same definition as AvailableEnergy()
EXTRA = {11: 0.0, -11: 2 * M_E, 22: 0.0,
         2212: 0.0, 2112: 0.0, -2212: M_P + M_P, -2112: M_N + M_P,
         13: M_MU, -13: M_MU, 15: M_TAU, -15: M_TAU,
         12: 0.0, -12: 0.0, 14: 0.0, -14: 0.0, 16: 0.0, -16: 0.0,
         211: M_PI, -211: M_PI, 111: M_PI0,
         321: M_K, -321: M_K, 130: M_K0, 310: M_K0, 311: M_K0, -311: M_K0}
for pdg, m in HYPERONS.items():
    EXTRA[pdg] = m - M_P          # hyperon: mass excess over the proton
    EXTRA[-pdg] = m + M_P         # antihyperon: annihilates with a nucleon


def m_extra(pdg, user):
    """m_extra for one PDG code, None if unknown."""
    if pdg in user:
        return user[pdg]
    if pdg in EXTRA:
        return EXTRA[pdg]
    if pdg > 1000000000:          # nuclei (100ZZZAAAI): kinetic energy only
        return 0.0
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("file")
    parser.add_argument("--tol", type=float, default=1e-5,
                        help="max relative residual (default 1e-5)")
    parser.add_argument("--abs-tol", type=float, default=1.0,
                        help="max absolute residual in MeV for events with no "
                             "available energy (default 1 MeV)")
    parser.add_argument("--mextra", action="append", default=[], metavar="PDG=MeV",
                        help="m_extra for a primary not in the table")
    args = parser.parse_args()
    user = {}
    for item in args.mextra:
        pdg, value = item.split("=")
        user[int(pdg)] = float(value)

    tree = uproot.open(args.file)["DREMTubesout"]
    names = [b for b in tree.keys() if b.startswith("EBal_")]
    if not names:
        sys.exit("no EBal_* columns in this file")
    a = tree.arrays(names + ["EnergyDepCalo", "PSEnergy", "VecLeakCounter",
                             "PrimaryParticleEnergy", "PrimaryPDGID"], library="np")

    pdgs = [int(p) for p in a["PrimaryPDGID"]]
    unknown = sorted({p for p in pdgs if m_extra(p, user) is None})
    if unknown:
        sys.exit(f"m_extra unknown for primary PDG {unknown}: "
                 "give it with --mextra PDG=MeV (A - K, see AvailableEnergy)")

    available = a["PrimaryParticleEnergy"] + np.array([m_extra(p, user) for p in pdgs])
    total = (a["EnergyDepCalo"] + a["PSEnergy"]
             + np.array([np.sum(v) for v in a["VecLeakCounter"]])
             + sum(a[n] for n in names))
    diff = total - available

    failed = False
    finite = np.isfinite(diff) & np.isfinite(available)
    if not finite.all():
        print(f"{np.count_nonzero(~finite)} events with a non-finite residual", file=sys.stderr)
        failed = True
    # relative residual where there is energy, absolute residual otherwise
    pos = finite & (available > 0)
    zero = finite & ~(available > 0)
    rel = np.abs(diff[pos]) / available[pos]
    print(f"{len(available)} events")
    if pos.any():
        print(f"  max |sum - E|/E = {rel.max():.2e} ({np.count_nonzero(pos)} events)")
        if rel.max() > args.tol:
            print(f"  {np.count_nonzero(rel > args.tol)} events above the tolerance {args.tol}",
                  file=sys.stderr)
            failed = True
    if zero.any():
        worst = np.abs(diff[zero]).max()
        print(f"  {np.count_nonzero(zero)} events with no available energy, max |sum - E| = {worst:.3g} MeV")
        if worst > args.abs_tol:
            failed = True
    if pos.any():
        for n in names:
            print(f"  {n:22s} {100 * np.mean(a[n][pos] / available[pos]):8.3f} %")
    if failed:
        sys.exit("energy balance does not close")


if __name__ == "__main__":
    main()
