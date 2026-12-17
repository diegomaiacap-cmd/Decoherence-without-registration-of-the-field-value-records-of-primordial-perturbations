"""Sections 4.3 and 5.3: record of one spectator vs the closed form (light environment, pointer q).
Also the split S(F), S(F|q) of Section 5.2 (reference case)."""
import os, sys, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import mpmath as mp
from gaussian_records import core, models, analytic
RESULTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
os.makedirs(RESULTS, exist_ok=True)

Ne, k, n = 6, 50, 7
ms2, me2 = "0.04", "0.25"
rows = []
print("rho      N   numerical  exact formula  weak mixing  difference")
for rho in ("0.030", "0.015", "0.003", "0.0005"):
    for N, S in zip((12, 24), models.constant_mixing(ms2, me2, rho, Ne, k, [12, 24])):
        num = core.holevo_q(S, [1], n)
        ex, wk, Da = analytic.light_record(ms2, me2, rho, Ne, N)
        rows.append(dict(rho=rho, N=N, numerical=float(num), exact=float(ex), weak=float(wk), Delta_a=float(Da)))
        print(f"{rho:7} {N:3}  {float(num):9.3f}  {float(ex):13.3f}  {float(wk):11.3f}  {float(num-ex):+.3f}", flush=True)
_, _, Da = analytic.light_record(ms2, me2, "0.03", Ne, 12)
print(f"Delta_a (rho=0.03) = {float(Da):.3e}  vs  -rho'^2/27 = {float(-(mp.sqrt(Ne)*mp.mpf('0.03'))**2/27):.3e}")
# split of the fragment entropy, reference case (late-time slopes)
S21, S24 = models.constant_mixing(ms2, me2, "0.03", Ne, k, [21, 24])
def parts(S):
    SF = core.sub(S, [1], n); ii = [1, 1 + n]
    c = mp.matrix([[S[a, 0]] for a in ii])
    return core.entropy(SF), core.entropy(SF - c * c.T / S[0, 0])
(a21, b21), (a24, b24) = parts(S21), parts(S24)
_, mu1, mu2, _ = analytic.eigenmodes(ms2, me2, "0.03", Ne)
nue = analytic.nu(me2)
print(f"late rates (N = 21 to 24): S(F) {float((a24-a21)/3):.3f} (nu1+nu_e = {float(analytic.nu(mu1)+nue):.3f});  S(F|q) {float((b24-b21)/3):.3f} (nu2+nu_e = {float(analytic.nu(mu2)+nue):.3f})")
json.dump(rows, open(os.path.join(RESULTS, "02_closed_form_light.json"), "w"), indent=1)
