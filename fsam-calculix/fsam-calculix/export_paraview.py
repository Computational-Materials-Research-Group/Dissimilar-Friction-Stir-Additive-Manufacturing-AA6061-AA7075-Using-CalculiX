"""
Convert CalculiX .frd results to ParaView time series (.vtu + series.pvd), plus a
moving tool geometry series (tool.pvd) on the same time axis.

  python export_paraview.py runs/th_L4.inp runs/th_L4.frd paraview_thermal_L4
  python export_paraview.py runs/mech_L3.inp runs/mech_L3.frd paraview_thermomech_L3 --every 3

In ParaView open <out>/series.pvd and <out>/tool/tool.pvd together.
"""
import argparse
import os
import shutil
import xml.etree.ElementTree as ET

import meshio
import numpy as np

import fsam_model as fm
from frd_reader import read_frd, read_inp_elements, read_inp_nodes


def write_pvd(path, entries):
    root = ET.Element("VTKFile", type="Collection", version="0.1", byte_order="LittleEndian")
    col = ET.SubElement(root, "Collection")
    for t, fn in entries:
        ET.SubElement(col, "DataSet", timestep=f"{t:.3f}", part="0", file=fn)
    ET.ElementTree(root).write(path)


def keep_step(s, every, sched):
    """Every n-th step plus the first/last tool position of each pass and every cooling step."""
    n = len(sched)
    if s > n:
        return True                                   # clamp-release step of the stress run
    kind = sched[s - 1][0]
    prev_kind = sched[s - 2][0] if s > 1 else "cool"
    next_kind = sched[s][0] if s < n else "cool"
    return s % every == 0 or kind == "cool" or prev_kind == "cool" or next_kind == "cool"


def results_series(inp, frd, out, every):
    sched = fm.schedule()
    nd, el = read_inp_nodes(inp), read_inp_elements(inp)
    ids = np.array(sorted(nd)); pos = np.zeros(ids.max() + 1, int); pos[ids] = np.arange(len(ids))
    pts = np.array([nd[i] for i in ids], np.float32)
    eids = np.array(sorted(el)); cells = pos[np.array([el[e] for e in eids])]
    zc = pts[cells][:, :, 2].mean(1); plate = (zc // fm.GEOM["t_plate"]).astype(int) + 1
    alloy = np.where(plate % 2 == 1, 6061, 7075)
    frames = {}
    for r in read_frd(frd):
        frames.setdefault(r["step"], {})[r["name"]] = r
    shutil.rmtree(out, ignore_errors=True); os.makedirs(out)
    peak = np.full(len(ids), fm.T_AMB); entries = []
    for s in sorted(frames):
        rr = frames[s]
        if "NDTEMP" not in rr:
            continue
        tr = rr["NDTEMP"]; p = pos[tr["ids"]]
        peak[p] = np.maximum(peak[p], tr["vals"][:, 0])
        if not keep_step(s, every, sched):
            continue
        active = np.zeros(len(ids), bool); active[p] = True
        T = np.full(len(ids), fm.T_AMB); T[p] = tr["vals"][:, 0]
        pdata = {"Temperature_C": T, "PeakTemperature_C": peak.copy()}
        if "DISP" in rr:
            U = np.zeros((len(ids), 3)); U[pos[rr["DISP"]["ids"]]] = rr["DISP"]["vals"][:, :3]
            pdata["Displacement_mm"] = U
        if "STRESS" in rr:
            S = np.zeros((len(ids), 6)); S[pos[rr["STRESS"]["ids"]]] = rr["STRESS"]["vals"][:, :6]
            sxx, syy, szz, sxy, syz, szx = S.T
            pdata.update(Stress_MPa=S, S11_longitudinal_MPa=sxx, S22_transverse_MPa=syy, S33_normal_MPa=szz,
                         vonMises_MPa=np.sqrt(0.5 * ((sxx - syy) ** 2 + (syy - szz) ** 2 + (szz - sxx) ** 2)
                                              + 3 * (sxy ** 2 + syz ** 2 + szx ** 2)))
        if "PE" in rr:
            Pe = np.zeros(len(ids)); Pe[pos[rr["PE"]["ids"]]] = rr["PE"]["vals"][:, 0]; pdata["PEEQ"] = Pe
        ca = active[cells].all(1); fn = f"step_{s:04d}.vtu"
        meshio.Mesh(pts, [("hexahedron", cells[ca])],
                    point_data={k: np.asarray(v, np.float32) for k, v in pdata.items()},
                    cell_data={"Plate": [plate[ca].astype(np.int16)], "Alloy": [alloy[ca].astype(np.int16)]}
                    ).write(os.path.join(out, fn), binary=True, compression="zlib")
        entries.append((tr["time"], fn, s))
    write_pvd(os.path.join(out, "series.pvd"), [(t, f) for t, f, _ in entries])
    return entries, sched


def _frustum(r0, r1, z0, z1, n=48):
    th = np.linspace(0, 2 * np.pi, n, endpoint=False); c, s = np.cos(th), np.sin(th)
    P = np.vstack([np.c_[r0 * c, r0 * s, np.full(n, z0)], np.c_[r1 * c, r1 * s, np.full(n, z1)], [[0, 0, z0], [0, 0, z1]]])
    T = []
    for i in range(n):
        j = (i + 1) % n
        T += [[i, j, n + j], [i, n + j, n + i], [2 * n, j, i], [2 * n + 1, n + i, n + j]]
    return P, np.array(T)


def tool_series(entries, sched, out):
    """Pin (r 3 -> 4 mm, 4 mm long), 24 mm shoulder and shank; lifted out during cooling."""
    parts = [(3.0, 4.0, -fm.TOOL["H_pin"], 0.0), (12.0, 12.0, 0.0, 5.0), (8.0, 8.0, 5.0, 25.0)]
    P, T, off = [], [], 0
    for prt in parts:
        p, t = _frustum(*prt); P.append(p); T.append(t + off); off += len(p)
    P0, T0 = np.vstack(P), np.vstack(T)
    os.makedirs(out, exist_ok=True); tool_entries = []
    for t, _, s in entries:
        kind, top, _, xt, _ = sched[min(s, len(sched)) - 1]
        ztop = fm.GEOM["t_plate"] * top
        pos = (xt, 0, ztop) if kind == "heat" else (fm.GEOM["x_end"], 0, ztop + 25.0)
        fn = f"tool_{s:04d}.vtu"
        meshio.Mesh((P0 + np.array(pos)).astype(np.float32), [("triangle", T0)]).write(
            os.path.join(out, fn), binary=True, compression="zlib")
        tool_entries.append((t, fn))
    write_pvd(os.path.join(out, "tool.pvd"), tool_entries)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inp"); ap.add_argument("frd"); ap.add_argument("out")
    ap.add_argument("--every", type=int, default=3, help="keep every n-th tool position")
    a = ap.parse_args()
    entries, sched = results_series(a.inp, a.frd, a.out, a.every)
    tool_series(entries, sched, os.path.join(a.out, "tool"))
    print(f"{len(entries)} frames written to {a.out}/series.pvd and {a.out}/tool/tool.pvd")


if __name__ == "__main__":
    main()
