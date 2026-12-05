#!/usr/bin/env python3
"""Merge and analyse the output of `h2plus fourd-td` (4D time-dependent laser run).

Usage: analyze_fourd_td.py [run_dir] [--ehr EHRENFEST_DIR] [--keep-chunks]

Writes, in run_dir:
  fourd_td_obs.dat     n t norm loss_electron loss_R <R> sigma_R P(R>Rd) <z> P_0..P_{nst-1}
  fourd_rhoRt.dat      t then rho(R_j,t) for the interior R points (R_j in the header)
  fourd_td_analysis.txt  summary: ionization, dissociation, populations, <R>(t), sigma_R(t)
  fourd_vs_ehrenfest.dat (with --ehr) t <R>_4D sigma_R R_Ehrenfest diff   -- the paper's rho^4D(R,t) vs R^EC(t) comparison
Chunk files are removed after a successful merge when fourd_td.done exists, unless --keep-chunks.
"""
import glob
import os
import re
import sys

import numpy as np


def chunks(d, prefix):
    files = glob.glob(os.path.join(d, prefix + "_*.dat"))
    files.sort(key=lambda f: int(re.search(r"_(\d+)\.dat$", f).group(1)))
    rows = [np.loadtxt(f, ndmin=2) for f in files]
    rows = [r for r in rows if r.size]
    return files, (np.vstack(rows) if rows else np.empty((0, 0)))


def dedup_sorted(a, col):
    _, idx = np.unique(a[::-1, col], return_index=True)
    a = a[::-1][idx]          # last occurrence of each key wins, sorted ascending by key
    return a


def main():
    argv = sys.argv[1:]
    keep = "--keep-chunks" in argv
    ehr = None
    if "--ehr" in argv:
        ehr = argv[argv.index("--ehr") + 1]
    pos = [a for i, a in enumerate(argv) if not a.startswith("--") and (i == 0 or argv[i - 1] != "--ehr")]
    d = pos[0] if pos else "."

    ofiles, obs = chunks(d, "fourd_td")
    rfiles, rho = chunks(d, "fourd_rho")
    if obs.size == 0:
        sys.exit("no fourd_td_*.dat chunks in " + d)
    obs = dedup_sorted(obs, 0)
    rho = dedup_sorted(rho, 0) if rho.size else rho
    nst = obs.shape[1] - 9
    np.savetxt(os.path.join(d, "fourd_td_obs.dat"), obs, fmt="%.14e",
               header="n t norm loss_electron loss_R <R> sigma_R P(R>Rd) <z> " +
                      " ".join(f"P_{v}" for v in range(nst)))
    Rj = None
    bo = os.path.join(d, "fourd_bo_curve.dat")
    if os.path.exists(bo):
        Rj = np.loadtxt(bo)[1:-1, 0]
    if rho.size:
        hdr = "t then rho(R_j,t)" + ("; R_j: " + " ".join(f"{r:.4f}" for r in Rj) if Rj is not None else "")
        np.savetxt(os.path.join(d, "fourd_rhoRt.dat"), rho, fmt="%.10e", header=hdr)

    n, t, norm, le, lR, Rav, sR, Pd, dz = obs[:, :9].T
    pops = obs[:, 9:]
    out = []
    out.append(f"records: {len(t)}   t = {t[0]:.2f} .. {t[-1]:.2f} a.u.")
    out.append(f"norm in box: final {norm[-1]:.6f}   (t=0: {norm[0]:.6f})")
    out.append(f"ionization (electron edge mask, cumulative): {le[-1]:.6f}")
    out.append(f"dissociation flux absorbed at large R (cumulative): {lR[-1]:.6f}   "
               f"still beyond R_d in box: {Pd[-1]:.6f}")
    out.append(f"bound-state populations at the end (stationary 4D states): " +
               "  ".join(f"P{v}={pops[-1, v]:.6f}" for v in range(nst)) +
               f"   sum={pops[-1].sum():.6f}")
    out.append(f"<R>: t=0 {Rav[0]:.5f}   max {Rav.max():.5f}   final {Rav[-1]:.5f};  sigma_R: t=0 {sR[0]:.5f}  max {sR.max():.5f}")
    if np.any(lR > 0) or le[-1] > 0:
        out.append(f"total probability accounted for: {norm[-1] + le[-1] + lR[-1]:.8f} (should be 1 up to propagation error)")

    if ehr:
        tf = os.path.join(ehr, "ehrenfest_trajectory.dat")
        if os.path.exists(tf):
            e = np.loadtxt(tf)
            te, Re = e[:, 1], e[:, 2]
            Rint = np.interp(t, te, Re, right=np.nan)
            diff = Rav - Rint
            m = ~np.isnan(diff)
            np.savetxt(os.path.join(d, "fourd_vs_ehrenfest.dat"),
                       np.column_stack([t, Rav, sR, Rint, diff]), fmt="%.10e",
                       header="t <R>_4D sigma_R_4D R_Ehrenfest <R>_4D-R_Ehrenfest")
            out.append(f"vs Ehrenfest ({tf}): max |<R>_4D - R_EC| = {np.nanmax(np.abs(diff[m])):.5f}")
            out_of_width = np.where(m & (np.abs(diff) > np.maximum(sR, 1e-12)))[0]
            out.append("  Ehrenfest stays within one sigma_R of <R>_4D for the whole run" if out_of_width.size == 0
                       else f"  first time |<R>_4D - R_EC| > sigma_R: t = {t[out_of_width[0]]:.1f} a.u.")
        else:
            out.append(f"--ehr given but {tf} not found (run analyze_ehrenfest.py there first)")
    txt = "\n".join(out)
    print(txt)
    with open(os.path.join(d, "fourd_td_analysis.txt"), "w") as fh:
        fh.write(txt + "\n")
    if not keep and os.path.exists(os.path.join(d, "fourd_td.done")):
        for f in ofiles + rfiles:
            os.remove(f)


if __name__ == "__main__":
    main()
