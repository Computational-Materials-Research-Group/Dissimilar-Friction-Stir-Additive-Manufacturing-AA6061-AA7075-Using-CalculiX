"""
Mesh-convergence metrics and Grid Convergence Index (GCI, Celik et al. 2008,
J. Fluids Eng. 130, 078001) for the FSAM runs in ./runs.

  python convergence.py --thermal L2 L3 L4 --mech L1 L2 L3

Writes runs/gci_thermal.csv and runs/gci_stress.csv (fine -> coarse order given by the level names).
"""
import argparse
import math
import os

import numpy as np
import pandas as pd

import fsam_model as fm
from frd_reader import read_frd, read_inp_nodes

WIN = (60.0, 140.0)   # x-window for averaging, away from the start and end of the weld


def h_rep(level):
    v = fm.LEVELS[level]
    return (v["hx"] * v["hy"] * v["hz"]) ** (1 / 3)


def _nodes(inp):
    nd = read_inp_nodes(inp)
    ids = np.array(sorted(nd))
    P = np.array([nd[i] for i in ids])
    pos = np.zeros(ids.max() + 1, int); pos[ids] = np.arange(len(ids))
    return ids, P, pos


def thermal_metrics(workdir, L):
    ids, P, pos = _nodes(os.path.join(workdir, f"th_{L}.inp"))
    peak = np.full(len(ids), fm.T_AMB)
    for r in read_frd(os.path.join(workdir, f"th_{L}.frd"), want=("NDTEMP",)):
        p = pos[r["ids"]]; peak[p] = np.maximum(peak[p], r["vals"][:, 0])
    win = (P[:, 0] >= WIN[0] - 1e-6) & (P[:, 0] <= WIN[1] + 1e-6)
    m = {}
    for z in (3, 6, 9, 12):
        m[f"peakT_centreline_z{z}_C"] = peak[win & (P[:, 1] < 1e-6) & (np.abs(P[:, 2] - z) < 1e-6)].mean()
    m["peakT_y16_z6_C"] = peak[win & (np.abs(P[:, 1] - 16) < 1e-6) & (np.abs(P[:, 2] - 6) < 1e-6)].mean()
    m["peakT_max_window_C"] = peak[win].max()
    return m


def stress_metrics(workdir, L):
    ids, P, pos = _nodes(os.path.join(workdir, f"mech_{L}.inp"))
    res = read_frd(os.path.join(workdir, f"mech_{L}.frd"), want=("STRESS", "DISP", "PE"))
    last = max(r["step"] for r in res)
    R = {r["name"]: r for r in res if r["step"] == last}
    S = np.zeros((len(ids), 6)); S[pos[R["STRESS"]["ids"]]] = R["STRESS"]["vals"][:, :6]
    U = np.zeros((len(ids), 3)); U[pos[R["DISP"]["ids"]]] = R["DISP"]["vals"][:, :3]
    sxx, syy, szz, sxy, syz, szx = S.T
    vm = np.sqrt(0.5 * ((sxx - syy) ** 2 + (syy - szz) ** 2 + (szz - sxx) ** 2) + 3 * (sxy ** 2 + syz ** 2 + szx ** 2))
    win = (P[:, 0] >= WIN[0] - 1e-6) & (P[:, 0] <= WIN[1] + 1e-6)
    cl = win & (P[:, 1] < 1e-6)
    zs = np.unique(P[cl, 2])
    prof = np.array([sxx[cl & (np.abs(P[:, 2] - z) < 1e-9)].mean() for z in zs])
    m = {}
    for zp, lab in [(1.5, "P1_AA6061"), (4.5, "P2_AA7075"), (7.5, "P3_AA6061"), (10.5, "P4_AA7075")]:
        m[f"S11_centreline_mid_{lab}_MPa"] = float(np.interp(zp, zs, prof))   # mid-thickness of each plate
    m["S11_centreline_top_MPa"] = float(prof[-1])
    top = win & (np.abs(P[:, 2] - 12) < 1e-9); ys = np.unique(P[top, 1])
    py = np.array([sxx[top & (np.abs(P[:, 1] - y) < 1e-9)].mean() for y in ys])
    k = np.where((py[:-1] > 0) & (py[1:] <= 0))[0][0]
    m["tensile_halfwidth_top_mm"] = float(ys[k] - py[k] * (ys[k + 1] - ys[k]) / (py[k + 1] - py[k]))
    m["vonMises_max_window_MPa"] = vm[win].max()
    m["Umag_max_mm"] = np.linalg.norm(U, axis=1).max()
    return m


def gci(h, phi, Fs=1.25):
    """Celik et al. 2008; h and phi ordered fine, medium, coarse."""
    (h1, h2, h3), (f1, f2, f3) = h, phi
    r21, r32, e21, e32 = h2 / h1, h3 / h2, f2 - f1, f3 - f2
    if abs(e21) < 1e-12:
        return dict(p=np.nan, phi_ext=f1, gci_fine_pct=0.0, convergence="exact")
    s = np.sign(e32 / e21); p = 1.0
    for _ in range(200):
        q = math.log((r21 ** p - s) / (r32 ** p - s)) if (r21 ** p - s) > 0 and (r32 ** p - s) > 0 else 0.0
        pn = abs(math.log(abs(e32 / e21)) + q) / math.log(r21)
        if abs(pn - p) < 1e-8:
            break
        p = pn
    return dict(p=p, phi_ext=(r21 ** p * f1 - f2) / (r21 ** p - 1),
                gci_fine_pct=100 * Fs * abs((f1 - f2) / f1) / (r21 ** p - 1),
                convergence="monotonic" if s > 0 else "oscillatory")


def table(metrics, levels):
    D = pd.DataFrame(metrics)
    c, m_, f = levels[-3:]            # coarse, medium, fine (last three given)
    rows = []
    for q in D.index:
        g = gci([h_rep(f), h_rep(m_), h_rep(c)], [D.loc[q, f], D.loc[q, m_], D.loc[q, c]])
        rows.append(dict(quantity=q, **{L: D.loc[q, L] for L in levels},
                         change_fine_vs_medium_pct=100 * (D.loc[q, f] - D.loc[q, m_]) / abs(D.loc[q, f]),
                         observed_order_p=g["p"], richardson_extrapolated=g["phi_ext"],
                         GCI_fine_pct=g["gci_fine_pct"], convergence=g["convergence"]))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--thermal", nargs="*", default=[], help="levels, coarse to fine (at least 3)")
    ap.add_argument("--mech", nargs="*", default=[], help="levels, coarse to fine (at least 3)")
    ap.add_argument("--workdir", default="runs")
    a = ap.parse_args()
    pd.set_option("display.width", 200)
    if len(a.thermal) >= 3:
        t = table({L: thermal_metrics(a.workdir, L) for L in a.thermal}, a.thermal)
        t.to_csv(os.path.join(a.workdir, "gci_thermal.csv"), index=False); print(t.round(3).to_string())
    if len(a.mech) >= 3:
        t = table({L: stress_metrics(a.workdir, L) for L in a.mech}, a.mech)
        t.to_csv(os.path.join(a.workdir, "gci_stress.csv"), index=False); print(t.round(3).to_string())


if __name__ == "__main__":
    main()
