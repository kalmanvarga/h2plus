# Effect of the electron-rotation term V_rot(R) omitted by the fixed axis, and of the diagonal correction (DBOC), on the
# vibrational levels. Input: data/vrot/vrot_*.dat written by scripts/vrot_electronic.py (cluster, scipy).
# usage: python3 scripts/vrot_levels.py        (numpy only; writes data/vrot/vrot_summary.txt)
import os, numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "data")
M = 1836.1526
MU = M / 2
AU_CM = 219474.6313705
MOSS_01 = 2191.1                                 # exact nonadiabatic J=0 fundamental of real H2+ (Moss 1993), as cited in main.tex


def spline(x, y, xn):
    """Natural cubic spline through (x, y), evaluated at xn (same as scripts/make_figures.py)."""
    n = len(x)
    h = np.diff(x)
    A = np.zeros((n, n)); b = np.zeros(n)
    A[0, 0] = A[-1, -1] = 1.0
    for i in range(1, n - 1):
        A[i, i - 1], A[i, i], A[i, i + 1] = h[i - 1], 2 * (h[i - 1] + h[i]), h[i]
        b[i] = 6 * ((y[i + 1] - y[i]) / h[i] - (y[i] - y[i - 1]) / h[i - 1])
    m = np.linalg.solve(A, b)
    k = np.clip(np.searchsorted(x, xn) - 1, 0, n - 2)
    u, w = xn - x[k], x[k + 1] - xn
    return (m[k] * w ** 3 + m[k + 1] * u ** 3) / (6 * h[k]) + (y[k] / h[k] - m[k] * h[k] / 6) * w + (y[k + 1] / h[k] - m[k + 1] * h[k] / 6) * u


def fd_states(R, U, n=4):
    """Lowest n levels and states of -1/(2 mu) d^2/dR^2 + U on the points R (three-point stencil, as scripts/make_figures.py)."""
    h = R[1] - R[0]
    t = 1.0 / (2 * MU * h * h)
    H = np.diag(2 * t + U) - t * np.eye(len(R), k=1) - t * np.eye(len(R), k=-1)
    E, C = np.linalg.eigh(H)
    return E[:n], C[:, :n]


def on(Rv, V, R):
    """V(R) by spline inside the computed range, end values held outside (the low chi_v vanish there; weight reported)."""
    return np.where(R < Rv[0], V[0], np.where(R > Rv[-1], V[-1], spline(Rv, V, np.clip(R, Rv[0], Rv[-1]))))


out = []


def P(s):
    out.append(s)
    print(s)


def corrections(f):
    """R, E_el, V_rot, DBOC (Richardson from the two h of the file) and the change from the finer h (error estimate)."""
    v = np.loadtxt(f"{D}/vrot/{f}")
    R = v[:, 0]
    E1, L1, B1, E2, L2, B2 = v[:, 1:7].T
    rich = lambda x1, x2: (4 * x2 - x1) / 3          # second-order scheme, h2 = h1 / 2
    L, B, E = rich(L1, L2), rich(B1, B2), rich(E1, E2)
    return R, E, L / (2 * MU * R * R), B, np.abs(L2 - L) / L, np.abs(B2 - B) / B


def interior_curve(d):
    a = np.loadtxt(f"{D}/{d}/fourd_bo_curve.dat")[1:-1]   # end points of these files are copies
    return a[:, 0], a[:, 1]


P("V_rot(R) = <L_x^2+L_y^2>_R/(2 mu R^2) (electron-rotation term omitted by the fixed axis, J = 0) and DBOC = <d_R phi|d_R phi>/(2 mu)")
P("electronic states: scripts/vrot_electronic.py (cylindrical m = 0 grid, two h, Richardson); levels on the R grids of make_figures.py\n")
models = {0.40: ("vrot_a040.dat", "a040_fourd_laser"), 0.32: ("vrot_a032.dat", "a032_fourd_laser"),
          0.16: ("vrot_a016.dat", "a016_fourd"), 0.0: ("vrot_coul.dat", None)}
for a, (f, d4) in models.items():
    if not os.path.exists(f"{D}/vrot/{f}"):
        P(f"a={a:.2f}: {f} missing"); continue
    Rv, Ev, Vr, Bv, eL, eB = corrections(f)
    if d4:
        R, U = interior_curve(d4)
    else:
        cc = np.loadtxt(f"{D}/coulomb/bo_curve_coulomb_fine.dat"); cc = cc[cc[:, 0] <= 8.0]
        R, U = cc[:, 0], cc[:, 1]
    tag = "Coulomb" if a == 0 else f"a={a:.2f}"
    s = (Rv >= R[0]) & (Rv <= R[-1])
    dE = Ev[s] - (spline(R, U, Rv[s]) - 1 / Rv[s])
    P(f"{tag}: E_el check vs the paper's U_BO - 1/R on R {Rv[s][0]:.1f}..{Rv[s][-1]:.1f}: max |diff| {abs(dE).max():.2e} hartree "
      f"(paper grid h vs converged 2D); Richardson change in <Lperp^2> max {eL.max():.1e}, in DBOC max {eB.max():.1e} (relative)")
    P(f"{tag}: at R={Rv[-1]:.1f}: V_rot {Vr[-1] * AU_CM:.2f} cm^-1, DBOC {Bv[-1] * AU_CM:.2f} cm^-1, ratio {Vr[-1] / Bv[-1]:.3f} "
      f"(separated atoms: ratio 2; Coulomb limits V_rot 1/(12 mu) = {AU_CM / (12 * MU):.2f}, DBOC 1/(24 mu) = {AU_CM / (24 * MU):.2f})")
    Rf = np.arange(R[0], R[-1] + 1e-9, 0.005)
    Uf = spline(R, U, Rf)
    Vf, Bf = on(Rv, Vr, Rf), on(Rv, Bv, Rf)
    E0, C0 = fd_states(Rf, Uf)
    out_w = ((Rf < Rv[0]) | (Rf > Rv[-1]))
    P(f"{tag}: chi_0..3 weight outside the computed V_rot range {Rv[0]:.1f}..{Rv[-1]:.1f}: {max((C0[out_w, v]**2).sum() for v in range(4)):.1e}")
    j = np.argmin(Uf)
    k = np.polyfit(Rf[j - 40:j + 41] - Rf[j], Uf[j - 40:j + 41], 2)[0] * 2
    dV = np.gradient(Vf, Rf)[j]
    P(f"{tag}: at R_e={Rf[j]:.3f}: V_rot {Vf[j] * AU_CM:.2f} cm^-1, dV_rot/dR {dV * AU_CM:.2f} cm^-1/bohr, DBOC {Bf[j] * AU_CM:.2f} cm^-1; "
      f"shift of R_e -dV/dR/U'' = {-dV / k:.2e} bohr")
    rows = {}
    for lab, add in (("V_rot", Vf), ("DBOC", Bf), ("DBOC+V_rot", Vf + Bf)):
        E1, _ = fd_states(Rf, Uf + add)
        first = np.array([(C0[:, v]**2 * add).sum() for v in range(4)])
        rows[lab] = E1 - E0
        P(f"{tag}: +{lab:10s} level shifts v=0..3 " + " ".join(f"{x * AU_CM:.3f}" for x in E1 - E0)
          + f" cm^-1 (first order " + " ".join(f"{x * AU_CM:.3f}" for x in first) + ")"
          + f"; d(omega01) {(E1[1] - E1[0] - E0[1] + E0[0]) * AU_CM:+.3f}, d(omega12) {(E1[2] - E1[1] - E0[2] + E0[1]) * AU_CM:+.3f} cm^-1"
          + f" of omega01 {(E0[1] - E0[0]) * AU_CM:.2f}")
    if d4:
        lev = np.loadtxt(f"{D}/{d4}/fourd_levels.dat")
        Eb, _ = fd_states(R, U); Ed, _ = fd_states(R, U + on(Rv, Bv, R))
        P(f"{tag}: on the 4D grid (dR={R[1] - R[0]:.3f}): 4D-BO " + " ".join(f"{x * AU_CM:.3f}" for x in lev[:4, 6])
          + " cm^-1; DBOC alone " + " ".join(f"{x * AU_CM:.3f}" for x in (Ed - Eb)[:4])
          + " ; remainder (2nd-order nonadiabatic) " + " ".join(f"{x * AU_CM:.3f}" for x in lev[:4, 6] - (Ed - Eb)[:4]))
    else:
        me = 2 * M / (2 * M + 1)                       # electronic reduced mass: E_el(R; me) = me E_el(me R)
        Ume = me * (spline(R, U - 1 / R, me * Rf)) + 1 / Rf
        Em, _ = fd_states(Rf, Ume)
        Ea, _ = fd_states(Rf, Ume + Vf + Bf)
        P(f"Coulomb: omega01 BO {(E0[1] - E0[0]) * AU_CM:.2f}; + electron reduced mass {(Em[1] - Em[0]) * AU_CM:.2f}; "
          f"+ DBOC + V_rot (full J=0 adiabatic) {(Ea[1] - Ea[0]) * AU_CM:.2f}; exact nonadiabatic {MOSS_01}")
    P("")
with open(f"{D}/vrot/vrot_summary.txt", "w") as fh:
    fh.write("\n".join(out) + "\n")
