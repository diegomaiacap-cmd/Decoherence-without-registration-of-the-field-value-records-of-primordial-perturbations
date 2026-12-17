"""Section 7.1: massless system with gradient-suppressed mixing; rate Re nu_e - 1/2 and freezing."""
import os, sys, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import mpmath as mp
from gaussian_records import core, models, analytic
RESULTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
os.makedirs(RESULTS, exist_ok=True)

Ne, k, n = 4, 50, 5
for me2, rho in (("0.04", "0.01"), ("0.25", "0.03"), ("1.0", "0.05"), ("1.75", "0.07"), ("2.1", "0.08"), ("4", "0.15")):
    Ss = models.gradient_mixing(me2, rho, Ne, k, [12, 15])
    s = [float(core.entropy(core.sub(S, [0], n))) for S in Ss]
    c = [float(core.holevo_q(S, [1], n)) for S in Ss]
    print(f"m_e^2 = {me2:5}: rate {(s[1]-s[0])/3:+.3f}  (predicted {float(analytic.gradient_rate(me2)):+.3f});  S(zeta) = {s[1]:.3f}, chi_1 = {c[1]:.3f}", flush=True)
