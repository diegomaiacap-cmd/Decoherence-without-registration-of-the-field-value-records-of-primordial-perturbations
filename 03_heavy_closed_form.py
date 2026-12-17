"""Sections 4.4 and 5.4: heavy-environment closed form, classicalization time, fragment additivity."""
import os, sys, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import mpmath as mp
from gaussian_records import core, models, analytic
RESULTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
os.makedirs(RESULTS, exist_ok=True)

k = 50
print("me2   rho    Ne   N   numerical  closed form")
for ms2, me2, rho, Ne in [("0.04", "4", "0.15", 6), ("0.04", "9", "0.2", 4), ("0.01", "4", "0.08", 4), ("0.04", "6.25", "0.1", 8)]:
    for N, S in zip((3, 8, 12), models.constant_mixing(ms2, me2, rho, Ne, k, [3, 8, 12])):
        print(f"{me2:5} {rho:5} {Ne:3} {N:3}  {float(core.holevo_q(S, [1], Ne+1)):9.3f}  {float(analytic.heavy_record(ms2, me2, rho, Ne, N)):9.3f}", flush=True)
Ncl = mp.findroot(lambda N: analytic.heavy_record("0.04", "4", "0.15", 4, N) - 1, 2.2)
print(f"classicalization time (chi = 1 nat), m_e = 2H, rho = 0.15, Ne = 4: N_cl = {float(Ncl):.3f}")
S = models.constant_mixing("0.04", "4", "0.15", 6, k, [12])[0]
c1 = core.holevo_q(S, [1], 7)
for f in (2, 3, 6):
    print(f"additivity: chi_f - chi_1 for f = {f}: {float(core.holevo_q(S, list(range(1, 1+f)), 7) - c1):.3f}  (1/2 ln f = {0.5*float(mp.log(f)):.3f})")
