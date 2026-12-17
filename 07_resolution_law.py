"""Section 4.7: resolution law J(v) = 1/2 ln[(lmax + lmin t^2)/(1 + t^2)] for the field value v = q."""
import os, sys, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import mpmath as mp
from gaussian_records import core, models, analytic
RESULTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
os.makedirs(RESULTS, exist_ok=True)

Ne, n = 6, 7
specs = {"heavy_constant": lambda N: models.constant_mixing("0.04", "4", "0.15", Ne, 50, [N])[0],
         "light_constant": lambda N: models.constant_mixing("0.04", "0.25", "0.03", Ne, 50, [N])[0],
         "light_turning": lambda N: models.turning("0.25", "0.1", Ne, 60, [N])[0]}
for name, make in specs.items():
    for N in (6, 12, 18):
        S = make(N)
        Ss, SF, C = core.two_mode_blocks(S, n)
        lmax, lmin, t, Jlaw = core.resolution_law(Ss, SF, C, (1, 0))
        Jex = core.info_from_conditional_det(SF, core.conditional_det_homodyne(Ss, SF, C, 0))
        print(f"{name} N={N}: 1/2 ln lmax = {float(mp.log(lmax)/2):.3f}  lmin = {float(lmin):.4f}  ln t_q = {float(mp.log(t)):.3f}  "
              f"J law = {float(Jlaw):.4f}  J exact = {float(Jex):.4f}  (difference {float(Jex - Jlaw):.4f}; bound 1 - ln 2 = 0.3069)", flush=True)
