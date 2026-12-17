"""Section 5.2: entropy and record rates (N = 10 to 14) and efficiency at N = 14; Ne = 4, k = 50."""
import os, sys, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import mpmath as mp
from gaussian_records import core, models, analytic
RESULTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
os.makedirs(RESULTS, exist_ok=True)

CASES = [("0.04", "0.10", "0.020"), ("0.04", "0.25", "0.015"), ("0.04", "0.25", "0.030"), ("0.04", "1.00", "0.050"),
         ("0.04", "4", "0.075"), ("0.04", "4", "0.150"), ("0.04", "9", "0.200"), ("0.01", "4", "0.080")]
Ne, k, n = 4, 50, 5
rows = []
print("ms2   me2   rho    nu1     nu2     dS/dN pred  meas    dchi/dN pred  meas    eta(N=14)")
for ms2, me2, rho in CASES:
    S10, S14 = models.constant_mixing(ms2, me2, rho, Ne, k, [10, 14])
    s10, s14 = core.entropy(core.sub(S10, [0], n)), core.entropy(core.sub(S14, [0], n))
    c10, c14 = core.holevo_q(S10, [1], n), core.holevo_q(S14, [1], n)
    _, mu1, mu2, _ = analytic.eigenmodes(ms2, me2, rho, Ne)
    r = dict(ms2=ms2, me2=me2, rho=rho, nu1=float(analytic.nu(mu1)), nu2=float(analytic.nu(mu2)),
             dS_pred=float(analytic.entanglement_rate(ms2, me2, rho, Ne)), dS=float((s14 - s10) / 4),
             dchi_pred=float(analytic.record_rate(ms2, me2, rho, Ne)), dchi=float((c14 - c10) / 4), eta=float(c14 / s14))
    rows.append(r)
    print(f"{ms2:5} {me2:5} {rho:6} {r['nu1']:.4f}  {r['nu2']:.4f}  {r['dS_pred']:.4f}     {r['dS']:.4f}  {r['dchi_pred']:.4f}        {r['dchi']:.4f}  {r['eta']:.3f}", flush=True)
json.dump(rows, open(os.path.join(RESULTS, "01_asymptotic_rates.json"), "w"), indent=1)
