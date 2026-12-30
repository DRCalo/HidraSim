#!/usr/bin/env python3
"""Check the per-event energy balance of a HidraSim output file.

EnergyDepCalo + PSEnergy + sum(VecLeakCounter) + sum(EBal_*)
    = PrimaryParticleEnergy + m_extra   (m_extra = A - K, see AvailableEnergy
      in src/DREMTubesEventAction.cc: 2 m_e for e+, mass for mesons/muons)

Usage: python3 energy_balance_check.py file.root [--tol 1e-5]
Needs uproot and numpy. Assumes one primary particle per event.
"""
import argparse
import sys

import numpy as np
import uproot

# extra energy available on top of the kinetic energy, by PDG code (MeV)
M_E = 0.51099895
EXTRA = {-11: 2 * M_E, 13: 105.6583755, -13: 105.6583755,
         211: 139.57039, -211: 139.57039, 111: 134.9768,
         321: 493.677, -321: 493.677, 130: 497.611, 22: 0.0,
         # antibaryons: m + m_p (annihilation); hyperons: m - m_p
         -2212: 2 * 938.27208816, -2112: 939.56542052 + 938.27208816,
         3122: 1115.683 - 938.27208816}
KNOWN = set(EXTRA) | {11, 2212, 2112}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("file")
    parser.add_argument("--tol", type=float, default=1e-5)
    args = parser.parse_args()

    tree = uproot.open(args.file)["DREMTubesout"]
    names = [b for b in tree.keys() if b.startswith("EBal_")]
    if not names:
        sys.exit("no EBal_* columns in this file")
    a = tree.arrays(names + ["EnergyDepCalo", "PSEnergy", "VecLeakCounter",
                             "PrimaryParticleEnergy", "PrimaryPDGID"], library="np")

    unknown = set(int(p) for p in a["PrimaryPDGID"]) - KNOWN
    if unknown:
        print(f"warning: m_extra unknown for PDG {sorted(unknown)}, using 0", file=sys.stderr)
    available = a["PrimaryParticleEnergy"] + np.array([EXTRA.get(int(p), 0.0) for p in a["PrimaryPDGID"]])
    total = (a["EnergyDepCalo"] + a["PSEnergy"]
             + np.array([np.sum(v) for v in a["VecLeakCounter"]])
             + sum(a[n] for n in names))
    rel = np.abs(total - available) / available

    print(f"{len(available)} events, max |sum - E|/E = {rel.max():.2e}")
    for n in names:
        print(f"  {n:22s} {100 * np.mean(a[n] / available):8.3f} %")
    if rel.max() > args.tol:
        sys.exit(f"energy balance does not close within {args.tol}")


if __name__ == "__main__":
    main()
