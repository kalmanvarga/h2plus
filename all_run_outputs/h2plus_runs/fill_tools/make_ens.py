# Wigner-type initial conditions for an Ehrenfest ensemble:
# R ~ N(<R>_0, sigma_R) of the 4D ground state, v ~ N(0, 1/(2 mu sigma_R)); the samples are then shifted and scaled
# so that the ensemble mean and (population, ddof = 0) standard deviation are exactly the targets (moment matching).
# This is the recipe of the a = 0.40 ensemble (ens_M2): its t = 0 ensemble width equals the 4D sigma_R to 1e-7.
# usage: make_ens.py Rmean sigma Req N seed out      (writes: index  R0-Req  v0  R0)
import sys, numpy as np
Rm, sR, Req, N, seed, out = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
mu = 1836.1526 / 2
rng = np.random.RandomState(seed)
R0 = rng.normal(Rm, sR, N); v0 = rng.normal(0.0, 1.0 / (2 * mu * sR), N)
sv = 1.0 / (2 * mu * sR)
R0 = Rm + (R0 - R0.mean()) * sR / R0.std(); v0 = (v0 - v0.mean()) * sv / v0.std()
with open(out, "w") as f:
    for i in range(N):
        f.write("%02d %.8f %.8e %.5f\n" % (i, R0[i] - Req, v0[i], R0[i]))
print("R mean %.6f sd %.6f (target %.6f)  v mean %.1e sd %.4e (target %.4e)" % (R0.mean(), R0.std(), sR, v0.mean(), v0.std(), sv))
