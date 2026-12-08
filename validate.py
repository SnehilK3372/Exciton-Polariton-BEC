"""Cross-check the two solvers.

Run both solvers first (see README), then:  python validate.py
Crank-Nicolson integrates the two-mode Gross-Pitaevskii equations for psi_L, psi_R;
Dormand-Prince integrates the (z, phi) Josephson equations. They share no code,
so agreement is a real check on both.
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).parent
TAGS = ["fig1_rabi", "fig1_ac_josephson", "fig2_anharmonic", "fig3_selftrapping"]
Z_TOL = 5e-3        # max |z_CN - z_DP|; DP output is interpolated onto the CN grid
PHI_TOL = 0.05      # final running phase, rad


def load(path):
    data = np.genfromtxt(path, delimiter=",", names=True)
    return data["t_ps"], data["z"], data["phi"]


ok = True
for tag in TAGS:
    t_cn, z_cn, phi_cn = load(ROOT / "CN" / f"{tag}.csv")
    t_dp, z_dp, phi_dp = load(ROOT / "DP" / f"{tag}.csv")
    dz = np.max(np.abs(z_cn - np.interp(t_cn, t_dp, z_dp)))
    dphi = abs(phi_cn[-1] - phi_dp[-1])
    good = dz < Z_TOL and dphi < PHI_TOL
    ok &= good
    print(f"{'ok  ' if good else 'FAIL'} {tag:20s} max|dz| = {dz:.2e}   |d phi_final| = {dphi:.2e} rad")

sys.exit(0 if ok else 1)
