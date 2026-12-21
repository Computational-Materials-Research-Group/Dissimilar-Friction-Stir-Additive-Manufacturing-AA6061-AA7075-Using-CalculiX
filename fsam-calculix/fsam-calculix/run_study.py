"""
Build and run the FSAM CalculiX models for one or more mesh levels.

Examples
  python run_study.py --thermal L1 L2 L3 L4 --mech L1 L2 L3
  python run_study.py --thermal L3 --mech L3 --ccx /path/to/ccx --threads 2

Thermal decks:  runs/th_<L>.inp   -> runs/th_<L>.frd
Stress decks:   runs/mech_<L>.inp -> runs/mech_<L>.frd  (temperatures read from th_<L>.frd)
"""
import argparse
import os
import shutil
import subprocess
import time

import fsam_model as fm
from frd_reader import temperatures_by_step


def run_ccx(ccx, job, workdir, threads):
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), CCX_NPROC_EQUATION_SOLVER=str(threads))
    t0 = time.time()
    with open(os.path.join(workdir, f"{job}.log"), "w") as log:
        subprocess.run([ccx, "-i", job], cwd=workdir, stdout=log, stderr=subprocess.STDOUT, env=env, check=True)
    print(f"  {job}: done in {time.time() - t0:.0f} s")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--thermal", nargs="*", default=[], choices=list(fm.LEVELS), help="levels for the heat-transfer runs")
    ap.add_argument("--mech", nargs="*", default=[], choices=list(fm.LEVELS), help="levels for the stress runs")
    ap.add_argument("--ccx", default=shutil.which("ccx") or "ccx", help="CalculiX executable")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--workdir", default="runs")
    ap.add_argument("--heat-scale", type=float, default=fm.HEAT_SCALE)
    ap.add_argument("--dstep", type=float, default=4.0, help="tool advance per step (mm)")
    ap.add_argument("--decks-only", action="store_true", help="write the .inp files but do not run CalculiX")
    a = ap.parse_args()
    os.makedirs(a.workdir, exist_ok=True)

    for L in a.thermal:
        mesh = fm.thermal_deck(os.path.join(a.workdir, f"th_{L}.inp"), L, dstep=a.dstep, heat_scale=a.heat_scale)
        print(f"thermal {L}: {mesh.n_nodes} nodes, {len(mesh.E)} elements")
        if not a.decks_only:
            run_ccx(a.ccx, f"th_{L}", a.workdir, a.threads)

    for L in a.mech:
        frd = os.path.join(a.workdir, f"th_{L}.frd")
        if not os.path.exists(frd):
            raise SystemExit(f"{frd} not found: run --thermal {L} first")
        mesh = fm.mech_deck(os.path.join(a.workdir, f"mech_{L}.inp"), L, temperatures_by_step(frd), dstep=a.dstep)
        print(f"stress {L}: {mesh.n_nodes} nodes, {len(mesh.E)} elements")
        if not a.decks_only:
            run_ccx(a.ccx, f"mech_{L}", a.workdir, a.threads)


if __name__ == "__main__":
    main()
