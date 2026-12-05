# H2+ paper project: compiled results (2026-12-05)

Fixed-axis H2+ (Cox & Varga): the 4D quantum, Ehrenfest and BOMD results in one folder.
Models are named by the soft-core length a (bohr). Old ACES run labels: a = 0.08 `baseline`, 0.16 `M1`, 0.32 `M3`, 0.40 `M2`.

| folder | content | source |
|---|---|---|
| `1_ground_state_nuclear/` | ground-state nuclear wavefunction for each model (below) | built from the code's output by `make_gs_nuclear.py` |
| `2_ensembles_32/` | the four 32-trajectory ensembles: every member's full output files | ACES `h2plus_runs` archive |
| `3_paper_package/` | manuscript, figures, reduced data, figure script, simulation code, `results_summary.txt` (its own `README.md` explains every data folder) | local `paper/` |
| `4_all_run_outputs/h2plus_runs/` | every other run directory from ACES: 4D stationary and laser runs, single Ehrenfest and BOMD runs, orientation scan, time-step and Krylov checks, dev tests, job logs | ACES `h2plus_runs` archive |

## 1. Ground-state nuclear wavefunction

`aXXX_gs_nuclear.dat`, one file per model, on the code's R grid. Each header gives the norm, <R> and sigma_R of each column.

| columns | meaning |
|---|---|
| `R` | internuclear distance (bohr) |
| `chi0_BO(R)` | BO vibrational ground state, sign chosen positive (from `bo_vibrational_wavefunctions*.dat`) |
| `rho0_4D(R)` | nuclear density of the 4D ground state, rho0(R) = int abs(Phi0(R,r))^2 d^3r (from `fourd_rhoR.dat`) |
| `sqrt(rho0_4D)(R)` | nuclear amplitude of the 4D ground state (exact factorization; real and positive for a ground state) |

| model | grid | 4D <R>_0 | 4D sigma_R |
|---|---|---|---|
| a = 0.08 | dR = 0.045 | BO only (no 4D run) | |
| a = 0.16 | dR = 0.04 | 2.3720 | 0.2518 |
| a = 0.32 | dR = 0.15 | 2.8028 | 0.2798 |
| a = 0.40 | dR = 0.15 | 3.0200 | 0.2945 |

The a = 0.32 and 0.40 values are the Wigner-sampling targets of the ensembles in the paper. <R>_0 equals the code's own value in `fourd_levels.dat` to 1e-6 (asserted by the script).
The full 4D ground state Phi0(R,r) is not included. It is in `fourd_states.bin` of `fourd_td_M2` (a = 0.40, 935 MB) and `fourd_td_M3` (a = 0.32, 1.8 GB) inside the ACES archive (see Excluded).

## 2. The 32-trajectory ensembles

| folder | ACES directory | method |
|---|---|---|
| `a040_ehrenfest/` | `ens_M2` | Ehrenfest, a = 0.40, 800 nm pulse along the bond |
| `a032_ehrenfest/` | `ens_M3` | Ehrenfest, a = 0.32 |
| `a040_bomd/` | `bomd/ens040` | BOMD from the same 32 initial conditions as `a040_ehrenfest` |
| `a032_bomd/` | `bomd/ens032` | BOMD from the same initial conditions as `a032_ehrenfest` |

- `ens_params.txt` holds the initial conditions: index, R0 - R_eq, v0, R0. They were drawn by `3_paper_package/code/make_ens.py` from the 4D ground-state <R>_0 and sigma_R above.
- Each `mNN/` (m00 to m31) holds one trajectory:

  | file | step | columns |
  |---|---|---|
  | `ehrenfest_trajectory.dat` | dt = 0.05, t = 0 to 1500, every step | n, t, R, v, F, norm, E_laser(t), <z> |
  | `ehrenfest_energy.dat` | | t, normalized electronic energy, field-free total energy, drift, n |
  | `bomd_traj.dat` | dt = 0.5, every step | n, t, R, v, F, norm, E_laser(t), <e.r>, E_el(R,E), U(R,E), field-free E_tot, CG iterations, CG residual squared |

  `ehrenfest_analysis.txt`, `run.log` and `*.out` are the run logs.
- `a040_ehrenfest/ens_members.dat` gives R(t) of all members side by side, and `ens_summary.dat` the survivor statistics. For a = 0.32 the same statistics are computed from the member files by `3_paper_package/scripts/make_figures.py`.

## Checks made when this folder was compiled

- The paper package's thinned member files (`members/m*_traj10.dat`, `m*_bomd_traj.dat`, 128 files) equal the matching rows of the full trajectories in `2_ensembles_32/` exactly (max difference 0).
- `scripts/make_figures.py` run on a copy of `3_paper_package/` reproduces its `results_summary.txt` exactly.
- `h2plus_full_update.f90` is identical (md5 2640d93b) in `3_paper_package/code/`, `4_all_run_outputs/h2plus_runs/dev/` and the local `H2+/` folder.

## Excluded

Checkpoints (`*.chk`) and binary wavefunction dumps (`*.bin`) were left out: 121 files, 11.4 GB. They remain in `/scratch/user/u.hc302684/archive/h2plus_runs.tar` on ACES.
