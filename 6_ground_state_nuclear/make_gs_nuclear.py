# Ground-state nuclear wavefunction of each paper model, from the code's own output files.
# usage: make_gs_nuclear.py <paper/data dir> <out dir>
import sys, numpy as np
src, out = sys.argv[1], sys.argv[2]
# model: (BO chi_v file, 4D rho_v file or None, 4D levels file or None)
models = {
    "a008": ("a008_bo/bo_vibrational_wavefunctions.dat", None, None),
    "a016": ("a016_fourd/bo_vibrational_wavefunctions_fourd.dat", "a016_fourd/fourd_rhoR.dat", "a016_fourd/fourd_levels.dat"),
    "a032": ("a032_fourd_laser/bo_vibrational_wavefunctions_fourd.dat", "a032_fourd_laser/fourd_rhoR.dat", "a032_fourd_laser/fourd_levels.dat"),
    "a040": ("a040_fourd_laser/bo_vibrational_wavefunctions_fourd.dat", "a040_fourd_laser/fourd_rhoR.dat", "a040_fourd_laser/fourd_levels.dat"),
}
for name, (fchi, frho, flev) in models.items():
    c = np.loadtxt(f"{src}/{fchi}")
    R, chi = c[:, 0], c[:, 1]
    dR = R[1] - R[0]
    assert np.allclose(np.diff(R), dR), name
    chi = chi * np.sign(chi[np.argmax(abs(chi))])          # overall sign is arbitrary; take chi_0 > 0
    nchi = (chi**2).sum() * dR
    mchi = (R * chi**2).sum() * dR
    hdr = [f"model a = {int(name[1:]) / 100:.2f} bohr; dR = {dR:.4f} bohr",
           f"BO chi_0: norm {nchi:.10f}, <R> {mchi:.6f}, sigma_R {np.sqrt((R**2 * chi**2).sum() * dR - mchi**2):.6f}"]
    cols, names = [R, chi], ["R", "chi0_BO(R)"]
    if frho:
        r = np.loadtxt(f"{src}/{frho}")
        assert np.allclose(np.diff(r[:, 0]), dR), name
        rho = np.zeros_like(R)
        idx = np.rint((r[:, 0] - R[0]) / dR).astype(int)       # rho grid is the chi grid without the boundary points
        assert np.allclose(R[idx], r[:, 0]), name
        rho[idx] = r[:, 1]
        n = rho.sum() * dR; m = (R * rho).sum() * dR; s = np.sqrt((R**2 * rho).sum() * dR - m**2)
        lev = np.loadtxt(f"{src}/{flev}")
        assert abs(m - lev[0, 4]) < 1e-6, (name, m, lev[0, 4])  # matches the code's own <R>_4D of v = 0
        hdr.append(f"4D ground state: norm {n:.10f}, <R>_0 {m:.6f} (fourd_levels.dat {lev[0, 4]:.6f}), sigma_R {s:.6f}, E_4D {lev[0, 1]:.12f} hartree")
        hdr.append("sqrt(rho0_4D) is the nuclear amplitude of the 4D ground state (exact factorization; real and positive for the ground state)")
        cols += [rho, np.sqrt(rho)]; names += ["rho0_4D(R)", "sqrt(rho0_4D)(R)"]
        print(name, f"<R>_0 {m:.4f} sigma_R {s:.4f} norm {n:.8f}")
    np.savetxt(f"{out}/{name}_gs_nuclear.dat", np.column_stack(cols), fmt="%.10e",
               header="\n".join(hdr + ["columns: " + "  ".join(names)]))
    print(name, f"chi0 norm {nchi:.8f}")
