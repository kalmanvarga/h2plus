# Electron-rotation term V_rot(R) = <L_x^2+L_y^2>/(2 mu R^2) and the diagonal correction (1/2mu)<d_R phi|d_R phi> of the
# fixed-axis model, from the BO electronic ground state phi(r;R) of H_e (Eq. He) solved in cylindrical coordinates (m = 0, gerade).
# Second-order differences on grids shifted by h/2 (axis and z = 0 mirror planes fall between points); run at two h for Richardson.
# usage: python vrot_electronic.py <a> <h1,h2> <R0:R1:dR> <L> <out.dat>      (needs scipy; run on the cluster)
import sys, time, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla

MU = 1836.1526 / 2
DELTA = 0.01                                   # R step for d_R phi (central difference)


def ground(a, R, h, nr, nz):
    """Normalized ground state psi[i_rho, j_z] (weight rho) and energy on the grid rho, z = (k + 1/2) h."""
    rho = (np.arange(nr) + 0.5) * h
    z = (np.arange(nz) + 0.5) * h
    rp, rm = rho + h / 2, rho - h / 2           # rho_{i+1/2}, rho_{i-1/2}; rm[0] = 0 closes the axis
    # rho * (-1/2)(1/rho) d/drho (rho d/drho), symmetric; Dirichlet beyond rho_max
    Kr = sp.diags([(rp + rm) / (2 * h * h), -rp[:-1] / (2 * h * h), -rp[:-1] / (2 * h * h)], [0, 1, -1])
    dz = np.full(nz, 1 / (h * h)); dz[0] = 1 / (2 * h * h)   # psi(-z) = psi(z): mirror at z = 0; Dirichlet beyond z_max
    Kz = sp.diags([dz, np.full(nz - 1, -1 / (2 * h * h)), np.full(nz - 1, -1 / (2 * h * h))], [0, 1, -1])
    P, Z = np.meshgrid(rho, z, indexing="ij")
    V = -1 / np.sqrt(P**2 + (Z - R / 2)**2 + a * a) - 1 / np.sqrt(P**2 + (Z + R / 2)**2 + a * a)
    Iz, Wr = sp.identity(nz), sp.diags(rho)
    A = (sp.kron(Kr, Iz) + sp.kron(Wr, Kz) + sp.diags((P * V).ravel())).tocsc()
    W = sp.kron(Wr, Iz).tocsc()
    E, v = sla.eigsh(A, k=1, M=W, sigma=-3.0, which="LM")   # shift below the spectrum: the lowest state
    psi = v[:, 0].reshape(nr, nz)
    psi /= np.sqrt((rho[:, None] * psi**2).sum()) * np.sign(psi.sum())
    return E[0], psi, rho, z


def lperp2(psi, rho, z, h):
    """<L_x^2+L_y^2> = int |(z d_rho - rho d_z) psi|^2 (m = 0); mirror at the axis and at z = 0, zero outside."""
    p = np.pad(psi, 1)
    p[0, :], p[:, 0] = p[1, :], p[:, 1]
    d_rho = (p[2:, 1:-1] - p[:-2, 1:-1]) / (2 * h)
    d_z = (p[1:-1, 2:] - p[1:-1, :-2]) / (2 * h)
    D = z[None, :] * d_rho - rho[:, None] * d_z
    return (rho[:, None] * D**2).sum()


a = float(sys.argv[1])
hs = [float(x) for x in sys.argv[2].split(",")]
r0, r1, dr = (float(x) for x in sys.argv[3].split(":"))
L = float(sys.argv[4])
Rs = np.arange(r0, r1 + 1e-9, dr)
rows = []
for R in Rs:
    row = [R]
    for h in hs:
        t0 = time.time()
        nr, nz = int(round(L / h)), int(round((R / 2 + DELTA + L) / h))   # one grid for R and R +- DELTA
        E, psi, rho, z = ground(a, R, h, nr, nz)
        _, pp, _, _ = ground(a, R + DELTA, h, nr, nz)
        _, pm, _, _ = ground(a, R - DELTA, h, nr, nz)
        l2 = lperp2(psi, rho, z, h)
        dboc = (rho[:, None] * (pp - pm)**2).sum() / (4 * DELTA**2) / (2 * MU)
        row += [E, l2, dboc]
        print(f"a={a} R={R:.3f} h={h} grid {nr}x{nz}: E_el {E:.10f} <Lperp^2> {l2:.8f} V_rot {l2 / (2 * MU * R * R):.6e} "
              f"DBOC {dboc:.6e} ({time.time() - t0:.1f} s)", flush=True)
    rows.append(row)
cols = "  ".join(f"E_el(h={h}) Lperp2(h={h}) DBOC(h={h})" for h in hs)
np.savetxt(sys.argv[5], np.array(rows), fmt="%.12e",
           header=f"a = {a}; box rho <= {L}, |z| <= R/2 + {DELTA} + {L}; mu = {MU}; V_rot = Lperp2/(2 mu R^2), DBOC in hartree\nR  {cols}")
