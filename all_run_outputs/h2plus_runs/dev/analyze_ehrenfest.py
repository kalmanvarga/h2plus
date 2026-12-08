#!/usr/bin/env python3
"""Merge the restart chunks written by `h2plus ehrenfest[-laser]` and analyse the trajectory.

Usage: analyze_ehrenfest.py [run_dir] [--keep-chunks]

Reads ehr_traj_<n>.dat / ehr_en_<n>.dat, writes ehrenfest_trajectory.dat and ehrenfest_energy.dat
(deduplicated by step number, later chunks win) and ehrenfest_analysis.txt with
  * the vibrational frequency of R(t), from (a) successive maxima/minima with parabolic
    interpolation and (b) a zero-padded FFT peak, in a.u. and cm^-1
  * energy drift (field-free runs) / final norm, max R, dissociation flag (laser runs)
Chunk files are deleted after a successful merge unless --keep-chunks is given.
"""
import glob
import os
import re
import sys

import numpy as np

AU_TO_CM = 219474.6313705


def load_chunks(pattern):
    files = glob.glob(pattern)
    files.sort(key=lambda f: int(re.search(r"_(\d+)\.dat$", f).group(1)))
    rows = []
    for f in files:
        a = np.loadtxt(f, ndmin=2)
        if a.size:
            rows.append(a)
    return files, (np.vstack(rows) if rows else np.empty((0, 0)))


def dedup(a, key_col):
    # later chunks win: keep the LAST occurrence of each step number
    _, idx = np.unique(a[::-1, key_col], return_index=True)
    keep = len(a) - 1 - idx
    return a[np.sort(keep)]


def peak_times(t, y):
    """times of local extrema (parabolic interpolation), returned as (maxima, minima)"""
    mx, mn = [], []
    for i in range(1, len(y) - 1):
        if y[i] > y[i - 1] and y[i] >= y[i + 1]:
            dst = mx
        elif y[i] < y[i - 1] and y[i] <= y[i + 1]:
            dst = mn
        else:
            continue
        den = y[i - 1] - 2 * y[i] + y[i + 1]
        d = 0.5 * (y[i - 1] - y[i + 1]) / den if den != 0 else 0.0
        dst.append(t[i] + d * (t[1] - t[0]))
    return np.array(mx), np.array(mn)


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    keep = "--keep-chunks" in sys.argv
    d = args[0] if args else "."
    tfiles, traj = load_chunks(os.path.join(d, "ehr_traj_*.dat"))
    efiles, en = load_chunks(os.path.join(d, "ehr_en_*.dat"))
    if traj.size == 0:
        sys.exit("no ehr_traj_*.dat chunks found in " + d)
    traj = dedup(traj, 0)
    traj = traj[np.argsort(traj[:, 0])]
    np.savetxt(os.path.join(d, "ehrenfest_trajectory.dat"), traj,
               header="n t R v F norm E_laser(t) <z>", fmt="%.14e")
    if en.size:
        en = dedup(en, 4)
        en = en[np.argsort(en[:, 4])]
        np.savetxt(os.path.join(d, "ehrenfest_energy.dat"), en,
                   header="t E_electronic(normalized) E_total(field-free) drift n", fmt="%.14e")

    n, t, R, v, F, norm, Ef, dz = traj.T
    out = []
    out.append(f"steps merged: {len(t)}   t = {t[0]:.3f} .. {t[-1]:.3f} a.u.   missing steps: "
               f"{int(n[-1] - n[0] + 1 - len(n))}")
    out.append(f"R: min {R.min():.6f}  max {R.max():.6f}  mean {R.mean():.6f}")
    out.append(f"norm: final {norm[-1]:.6f}  min {norm.min():.6f}")
    laser = np.any(Ef != 0)
    if en.size:
        out.append(f"energy drift (field-free total energy): max|drift| {np.abs(en[:, 3]).max():.3e} a.u.")

    dt = t[1] - t[0]
    if not laser and len(t) > 10:
        y = R - R.mean()
        mx, mn = peak_times(t, R)
        # period from successive maxima and minima
        periods = []
        for p in (mx, mn):
            if len(p) >= 2:
                periods.append((p[-1] - p[0]) / (len(p) - 1))
        if periods:
            T = float(np.mean(periods))
            w = 2 * np.pi / T
            out.append(f"extrema: {len(mx)} maxima / {len(mn)} minima -> period {T:.4f} a.u. "
                       f"omega = {w:.8f} a.u. = {w * AU_TO_CM:.3f} cm^-1")
        nfft = 1 << int(np.ceil(np.log2(len(y) * 16)))
        spec = np.abs(np.fft.rfft(y * np.hanning(len(y)), nfft))
        k = int(np.argmax(spec[1:])) + 1
        if 1 <= k < len(spec) - 1:
            den = spec[k - 1] - 2 * spec[k] + spec[k + 1]
            kk = k + (0.5 * (spec[k - 1] - spec[k + 1]) / den if den != 0 else 0.0)
        else:
            kk = k
        wf = 2 * np.pi * kk / (nfft * dt)
        out.append(f"FFT peak (Hann, x16 zero pad): omega = {wf:.8f} a.u. = {wf * AU_TO_CM:.3f} cm^-1   "
                   f"(resolution 2pi/T = {2 * np.pi / (len(t) * dt) * AU_TO_CM:.1f} cm^-1; only this many periods: "
                   f"{len(t) * dt / (2 * np.pi / max(wf, 1e-12)):.2f})")
    if laser:
        out.append(f"laser: peak |E| = {np.abs(Ef).max():.5f}  ionization (1-norm) = {1 - norm[-1]:.4f}")
        out.append(f"final R = {R[-1]:.4f}  final v = {v[-1]:.3e}  ->  "
                   f"{'dissociating (v>0 and R growing)' if R[-1] > R[0] + 1.0 and v[-1] > 0 else 'bound / vibrationally excited'}")
    txt = "\n".join(out)
    print(txt)
    with open(os.path.join(d, "ehrenfest_analysis.txt"), "w") as fh:
        fh.write(txt + "\n")
    if not keep and os.path.exists(os.path.join(d, "ehrenfest.done")):
        for f in tfiles + efiles:
            os.remove(f)


if __name__ == "__main__":
    main()
