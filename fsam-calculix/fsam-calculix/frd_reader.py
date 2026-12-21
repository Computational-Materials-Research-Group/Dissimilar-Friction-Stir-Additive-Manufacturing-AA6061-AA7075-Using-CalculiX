"""Minimal reader for CalculiX ASCII .frd result files (nodal result blocks)."""
import numpy as np


def read_inp_nodes(path):
    """{node id: (x, y, z)} from the *NODE block of a CalculiX .inp file."""
    out, on = {}, False
    for line in open(path):
        if line.startswith("*"):
            u = line.upper()
            on = u.startswith("*NODE") and not u.startswith("*NODE FILE")
            continue
        if on:
            a = line.split(",")
            out[int(a[0])] = (float(a[1]), float(a[2]), float(a[3]))
    return out


def read_inp_elements(path):
    """{element id: [8 node ids]} from the *ELEMENT blocks."""
    out, on = {}, False
    for line in open(path):
        if line.startswith("*"):
            on = line.upper().startswith("*ELEMENT")
            continue
        if on:
            a = [int(x) for x in line.split(",")]
            out[a[0]] = a[1:9]
    return out


def read_frd(path, want=("NDTEMP", "DISP", "STRESS", "PE"), steps=None):
    """Result blocks as a list of dicts {name, time, step, comps, ids, vals}.
    Blocks cut short (damaged files) are skipped with a message."""
    results, bad = [], 0
    with open(path, errors="replace") as f:
        buf = None

        def nxt():
            nonlocal buf
            if buf is not None:
                line, buf = buf, None
                return line
            return f.readline()

        while True:
            line = nxt()
            if not line:
                break
            if not line.startswith("  100CL"):
                continue
            try:
                t = float(line[12:24]); step = int(line[58:63])
                hdr = nxt(); name = hdr[5:13].strip(); ncomp = int(hdr[13:18])
            except ValueError:
                bad += 1
                continue
            comps = [nxt()[5:13].strip() for _ in range(ncomp)]
            keep = name in want and (steps is None or step in steps)
            ids, vals, ok = [], [], True
            while True:
                l = nxt()
                if not l or l.startswith(" -3"):
                    break
                if l.startswith(" -1"):
                    if keep:
                        try:
                            vals.append([float(l[13 + 12 * k:25 + 12 * k]) for k in range((len(l.rstrip()) - 13) // 12)])
                            ids.append(int(l[3:13]))
                        except ValueError:
                            ok = False
                elif l.startswith(" -2"):
                    if keep and vals:
                        try:
                            vals[-1] += [float(l[13 + 12 * k:25 + 12 * k]) for k in range((len(l.rstrip()) - 13) // 12)]
                        except ValueError:
                            ok = False
                else:
                    ok = False; buf = l
                    break
            if keep:
                if ok and ids:
                    w = max(len(v) for v in vals)
                    vals = [v + [np.nan] * (w - len(v)) for v in vals]
                    results.append(dict(name=name, time=t, step=step, comps=comps,
                                        ids=np.array(ids), vals=np.array(vals)))
                else:
                    bad += 1
    if bad:
        print(f"read_frd: {bad} damaged block(s) skipped in {path}")
    return results


def temperatures_by_step(frd_path):
    """{step: {node id: T}} from a heat-transfer .frd (last output of each step)."""
    out = {}
    for r in read_frd(frd_path, want=("NDTEMP",)):
        out[r["step"]] = dict(zip(r["ids"].tolist(), r["vals"][:, 0].tolist()))
    return out
