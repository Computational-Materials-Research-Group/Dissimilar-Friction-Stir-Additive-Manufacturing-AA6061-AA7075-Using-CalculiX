"""
Mesh and CalculiX input-deck generator for dissimilar friction stir additive
manufacturing (FSAM) of an AA6061 / AA7075 / AA6061 / AA7075 plate stack.

Process and geometry after Venkit et al. (2022), Materials 15, 7369,
doi:10.3390/ma15207369. Heat input after the analytical model of Schmidt, Hattel
and Wert (2004), Modelling Simul. Mater. Sci. Eng. 12, 143,
doi:10.1088/0965-0393/12/1/013, scaled by a calibration factor.

Units: mm, tonne, s, N, MPa, mJ (temperature in degC).
"""
import math
import numpy as np

# --------------------------------------------------------------------------
# Materials: approximate temperature-dependent handbook values (assumed)
# --------------------------------------------------------------------------
T_TAB = [25, 100, 200, 300, 400, 500]
MATERIALS = {
    "AA6061": dict(rho=2.70e-9, k=[167, 177, 184, 190, 194, 197],
                   cp=[896, 951, 1004, 1054, 1100, 1150],
                   E=[68.9e3, 66.2e3, 59.2e3, 47.6e3, 31.7e3, 15e3], nu=0.33,
                   alpha=[23.4e-6, 24.1e-6, 25.1e-6, 26.0e-6, 27.0e-6, 28.0e-6],
                   sy=[276, 262, 214, 103, 35, 12]),
    "AA7075": dict(rho=2.81e-9, k=[130, 140, 150, 160, 165, 170],
                   cp=[960, 1000, 1050, 1100, 1150, 1200],
                   E=[71.7e3, 69.0e3, 62.0e3, 52.0e3, 40.0e3, 25e3], nu=0.33,
                   alpha=[23.6e-6, 24.2e-6, 25.0e-6, 26.0e-6, 27.0e-6, 28.0e-6],
                   sy=[503, 450, 280, 90, 40, 15]),
}
PLATE_ALLOY = {1: "AA6061", 2: "AA7075", 3: "AA6061", 4: "AA7075"}

# --------------------------------------------------------------------------
# Process (Venkit et al. 2022): (top plate added, rpm, traverse mm/min)
# --------------------------------------------------------------------------
PASSES = [(2, 1100, 50.0), (3, 1200, 40.0), (4, 1100, 50.0)]
TOOL = dict(R_shoulder=12.0, R_pin=3.5, H_pin=4.0, F_axial=20e3, mu=0.4)
GEOM = dict(Lx=200.0, Wy=75.0, t_plate=3.0, n_plates=4, x_start=20.0, x_end=180.0)
HEAT_SCALE = 0.185      # calibration: stir-zone peak ~0.9 x AA7075 solidus
H_FREE, H_ANVIL, T_AMB = 0.015, 0.5, 25.0   # 15 W/m2K, 500 W/m2K (N/(s mm K))

# Mesh levels of the convergence study (near-weld element sizes, mm)
LEVELS = {
    "L1": dict(hx=4.0,       hy=2.0,       hz=1.5,  nyc=6),
    "L2": dict(hx=200 / 75,  hy=16 / 12,   hz=1.0,  nyc=9),
    "L3": dict(hx=2.0,       hy=1.0,       hz=0.75, nyc=12),
    "L4": dict(hx=200 / 150, hy=16 / 24,   hz=0.5,  nyc=18),
}
for _v in LEVELS.values():
    _v["grow"] = 1.25 ** (6 / _v["nyc"])


def heat_terms(rpm, F=TOOL["F_axial"], Rs=TOOL["R_shoulder"], Rp=TOOL["R_pin"],
               Hp=TOOL["H_pin"], mu=TOOL["mu"]):
    """Schmidt-Hattel heat generation with tau = mu * p. Returns omega, tau,
    Q_shoulder, Q_pin (N mm/s = mW)."""
    omega = rpm * 2 * math.pi / 60
    tau = mu * F / (math.pi * Rs ** 2)
    q_sh = 2 / 3 * math.pi * omega * tau * (Rs ** 3 - Rp ** 3)
    q_pin = 2 / 3 * math.pi * omega * tau * (Rp ** 3 + 3 * Rp ** 2 * Hp)
    return omega, tau, q_sh, q_pin


def graded(L, fine_len, h_fine, n_coarse, r):
    a = np.arange(0, fine_len + 1e-9, h_fine)
    rem = L - fine_len
    h0 = rem * (r - 1) / (r ** n_coarse - 1)
    return np.concatenate([a, fine_len + np.cumsum(h0 * r ** np.arange(n_coarse))])


class Mesh:
    """Structured hexahedral half model (y >= 0 is meshed, y = 0 is the weld centreline)."""

    def __init__(self, hx, hy, hz, nyc, grow):
        g = GEOM
        self.xs = np.linspace(0, g["Lx"], int(round(g["Lx"] / hx)) + 1)
        self.ys = graded(g["Wy"], 16.0, hy, nyc, grow)
        self.zs = np.linspace(0, g["t_plate"] * g["n_plates"],
                              int(round(g["t_plate"] / hz)) * g["n_plates"] + 1)
        nx, ny, nz = len(self.xs), len(self.ys), len(self.zs)
        self.nx, self.ny, self.nz = nx, ny, nz
        self.nid = lambda i, j, k: 1 + i + j * nx + k * nx * ny
        info, conn, eid = [], {}, 0
        for k in range(nz - 1):
            for j in range(ny - 1):
                for i in range(nx - 1):
                    eid += 1
                    n = self.nid
                    conn[eid] = [n(i, j, k), n(i + 1, j, k), n(i + 1, j + 1, k), n(i, j + 1, k),
                                 n(i, j, k + 1), n(i + 1, j, k + 1), n(i + 1, j + 1, k + 1), n(i, j + 1, k + 1)]
                    zc = (self.zs[k] + self.zs[k + 1]) / 2
                    info.append((eid, (self.xs[i] + self.xs[i + 1]) / 2, (self.ys[j] + self.ys[j + 1]) / 2, zc,
                                 int(zc // g["t_plate"]) + 1, i, j, k,
                                 self.xs[i + 1] - self.xs[i], self.ys[j + 1] - self.ys[j], self.zs[k + 1] - self.zs[k]))
        self.E = np.array(info)
        self.plate = self.E[:, 4].astype(int)
        self.conn = conn

    @property
    def n_nodes(self):
        return self.nx * self.ny * self.nz

    def node_ids(self):
        return list(range(1, self.n_nodes + 1))

    def node_lines(self):
        out = []
        for k in range(self.nz):
            for j in range(self.ny):
                for i in range(self.nx):
                    out.append(f"{self.nid(i, j, k)},{self.xs[i]:.4f},{self.ys[j]:.4f},{self.zs[k]:.4f}")
        return out

    def nset(self, name, mask):
        ids = [self.nid(i, j, k) for i in range(self.nx) for j in range(self.ny) for k in range(self.nz)
               if mask(self.xs[i], self.ys[j], self.zs[k])]
        return [f"*NSET,NSET={name}"] + [",".join(map(str, ids[c:c + 12])) for c in range(0, len(ids), 12)]

    def films(self, top):
        """Convection on the free faces of the active stack (plates 1..top)."""
        out = ["*FILM,OP=NEW"]
        for r in self.E[self.plate <= top]:
            e = int(r[0]); i, j, k = int(r[5]), int(r[6]), int(r[7])
            if k == 0:
                out.append(f"{e},F1,{T_AMB:.0f}.,{H_ANVIL}")
            if int(r[4]) == top and abs(r[3] + r[10] / 2 - GEOM["t_plate"] * top) < 1e-6:
                out.append(f"{e},F2,{T_AMB:.0f}.,{H_FREE}")
            if j == self.ny - 2:
                out.append(f"{e},F5,{T_AMB:.0f}.,{H_FREE}")
            if i == 0:
                out.append(f"{e},F6,{T_AMB:.0f}.,{H_FREE}")
            if i == self.nx - 2:
                out.append(f"{e},F4,{T_AMB:.0f}.,{H_FREE}")
        return out

    def heat_loads(self, xt, top, rpm, scale):
        """Shoulder surface flux (q ~ r) and pin volume flux at tool position xt."""
        Rs, Rp, Hp = TOOL["R_shoulder"], TOOL["R_pin"], TOOL["H_pin"]
        omega, tau, q_sh, q_pin = heat_terms(rpm)
        q_sh *= scale; q_pin *= scale
        E, ztop = self.E, GEOM["t_plate"] * top
        te = E[(self.plate == top) & (np.abs(E[:, 3] + E[:, 10] / 2 - ztop) < 1e-6)]
        r = np.hypot(te[:, 1] - xt, te[:, 2]); sel = (r > Rp) & (r <= Rs)
        q = omega * tau * r[sel]
        q *= (q_sh / 2) / np.sum(q * te[sel, 8] * te[sel, 9])          # half model, renormalised
        out = ["*DFLUX,OP=NEW"] + [f"{int(e)},S2,{qq:.5f}" for e, qq in zip(te[sel, 0], q)]
        rp = np.hypot(E[:, 1] - xt, E[:, 2])
        pin = (rp <= Rp) & (E[:, 3] < ztop) & (E[:, 3] > ztop - Hp)
        qb = (q_pin / 2) / np.sum(E[pin, 8] * E[pin, 9] * E[pin, 10])
        out += [f"{int(e)},BF,{qb:.5f}" for e in E[pin, 0]]
        return out


def material_cards(name, mech):
    m = MATERIALS[name]
    s = [f"*MATERIAL,NAME={name}", "*DENSITY", f"{m['rho']:.4e}", "*CONDUCTIVITY"]
    s += [f"{k:.1f},{t}" for k, t in zip(m["k"], T_TAB)]
    s += ["*SPECIFIC HEAT"] + [f"{c * 1e6:.4e},{t}" for c, t in zip(m["cp"], T_TAB)]
    if mech:
        s += ["*ELASTIC"] + [f"{e:.1f},{m['nu']},{t}" for e, t in zip(m["E"], T_TAB)]
        s += ["*EXPANSION,ZERO=25"] + [f"{a:.3e},{t}" for a, t in zip(m["alpha"], T_TAB)]
        s += ["*PLASTIC"]
        for sy, t in zip(m["sy"], T_TAB):   # small hardening added for convergence
            s += [f"{sy:.1f},0.0,{t}", f"{sy * 1.25 + 5:.1f},0.05,{t}", f"{sy * 1.4 + 10:.1f},0.5,{t}"]
    return s


def _header(mesh, title, mech):
    L = ["*HEADING", title, "*NODE"] + mesh.node_lines()
    et = "C3D8" if mech else "DC3D8"
    for p in range(1, 5):
        L += [f"*ELEMENT,TYPE={et},ELSET=L{p}"]
        L += [f"{int(e)}," + ",".join(map(str, mesh.conn[int(e)])) for e in mesh.E[mesh.plate == p, 0]]
    for p in range(1, 5):
        L += [f"*SOLID SECTION,ELSET=L{p},MATERIAL={PLATE_ALLOY[p]}"]
    for m in MATERIALS:
        L += material_cards(m, mech)
    Wy = GEOM["Wy"]
    L += mesh.nset("NSYM", lambda x, y, z: abs(y) < 1e-9)
    L += mesh.nset("NBOT", lambda x, y, z: abs(z) < 1e-9)
    L += mesh.nset("NCLAMP", lambda x, y, z: abs(y - Wy) < 1e-9)
    L += mesh.nset("NX0", lambda x, y, z: abs(x) < 1e-9 and abs(y - Wy) < 1e-9 and abs(z) < 1e-9)
    L += mesh.nset("NALL", lambda x, y, z: True)
    L += ["*INITIAL CONDITIONS,TYPE=TEMPERATURE", f"NALL,{T_AMB}"]
    return L


def schedule(dstep=4.0, tcool=900.0):
    """List of steps: (kind, top plate, rpm, x_tool, dt)."""
    out = []
    xpos = np.arange(GEOM["x_start"], GEOM["x_end"] + 1e-9, dstep)
    for top, rpm, v in PASSES:
        dt = dstep / (v / 60)
        for xt in xpos:
            out.append(("heat", top, rpm, float(xt), dt))
        out.append(("cool", top, rpm, float("nan"), tcool))
    return out


def thermal_deck(path, level, dstep=4.0, tcool=900.0, heat_scale=HEAT_SCALE):
    """Transient heat-transfer deck (DC3D8), plates activated pass by pass."""
    mesh = Mesh(**LEVELS[level])
    L = _header(mesh, f"FSAM AA6061/AA7075 thermal {level}", mech=False)
    out = ["*NODE FILE,FREQUENCY=100000", "NT"]
    first, prev_top = True, 2
    for kind, top, rpm, xt, dt in schedule(dstep, tcool):
        if kind == "heat":
            s = ["*STEP,INC=1000", "*HEAT TRANSFER", f"{dt / 2},{dt},{dt / 5000},{dt / 2}"]
            if first:
                s += ["*MODEL CHANGE,TYPE=ELEMENT,REMOVE", "L3,L4"]; first = False
            if top != prev_top:
                s += ["*MODEL CHANGE,TYPE=ELEMENT,ADD", f"L{top}"]; prev_top = top
            s += mesh.films(top) + mesh.heat_loads(xt, top, rpm, heat_scale)
        else:
            s = ["*STEP,INC=1000", "*HEAT TRANSFER", f"2.0,{dt},0.01,{dt / 4}"] + mesh.films(top) + ["*DFLUX,OP=NEW"]
        L += s + out + ["*END STEP"]
    open(path, "w").write("\n".join(L) + "\n")
    return mesh


def mech_deck(path, level, step_temps, dstep=4.0, tcool=900.0, solver="ITERATIVE CHOLESKY"):
    """Sequentially coupled quasi-static elasto-plastic deck (C3D8).
    step_temps: dict {thermal step number: {node id: temperature}} read from the thermal .frd."""
    mesh = Mesh(**LEVELS[level])
    L = _header(mesh, f"FSAM AA6061/AA7075 stress {level}", mech=True)
    L += ["*BOUNDARY", "NSYM,2,2", "NBOT,3,3"]
    nodes = mesh.node_ids()
    nmax = max(step_temps)
    out = ["*NODE FILE,FREQUENCY=100000", "NT,U", "*EL FILE,FREQUENCY=100000", "S,PEEQ"]

    def temps(k):
        d = step_temps[min(k, nmax)]
        return ["*TEMPERATURE"] + [f"{n},{d.get(n, T_AMB):.2f}" for n in nodes]

    first, prev_top, k = True, 2, 0
    for kind, top, rpm, xt, dt in schedule(dstep, tcool):
        k += 1
        s = ["*STEP,INC=1000", f"*STATIC,SOLVER={solver}", "0.25,1.,1e-5,0.5"]
        if first:
            s += ["*CONTROLS,PARAMETERS=FIELD,FIELD=DISPLACEMENT", "0.02,0.05",
                  "*MODEL CHANGE,TYPE=ELEMENT,REMOVE", "L3,L4",
                  "*BOUNDARY", "NCLAMP,1,3",
                  "*CONTROLS,PARAMETERS=TIME INCREMENTATION", "8,10,9,40,12,4,,20"]
            first = False
        if kind == "heat" and top != prev_top:
            s += ["*MODEL CHANGE,TYPE=ELEMENT,ADD", f"L{top}"]; prev_top = top
        L += s + temps(k) + out + ["*END STEP"]
    # release the clamps, keep symmetry + anvil + one node against x rigid-body motion
    L += ["*STEP,INC=100", f"*STATIC,SOLVER={solver}", "0.25,1.,1e-5,0.5",
          "*BOUNDARY,OP=NEW", "NSYM,2,2", "NBOT,3,3", "NX0,1,1"] + temps(k + 1) + out + ["*END STEP"]
    open(path, "w").write("\n".join(L) + "\n")
    return mesh
