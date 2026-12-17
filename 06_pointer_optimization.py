"""Section 4.6: optimal Gaussian measurement on the system (brute force vs Adesso-Datta), discord,
and sensitivity of the optimal classical correlation to the measurement angle (N = 12, Ne = 6)."""
import os, sys, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import mpmath as mp
from gaussian_records import core, models, analytic
RESULTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
os.makedirs(RESULTS, exist_ok=True)

Ne, n, N = 6, 7, 12
cases = {"heavy_constant": models.constant_mixing("0.04", "4", "0.15", Ne, 50, [N])[0],
         "light_constant": models.constant_mixing("0.04", "0.25", "0.03", Ne, 50, [N])[0],
         "light_turning": models.turning("0.25", "0.1", Ne, 60, [N])[0]}
for name, S in cases.items():
    Ss, SF, C = core.two_mode_blocks(S, n)
    I = core.mutual_information(S, [0], [1], n)
    f = lambda th: core.conditional_det_homodyne(Ss, SF, C, th)
    # coarse scan + golden-section refinement of the homodyne angle
    th0 = min((mp.pi * i / 4000 for i in range(4000)), key=f)
    lo, hi = th0 - mp.pi / 4000, th0 + mp.pi / 4000
    for _ in range(400):
        a, b = lo + (hi - lo) * mp.mpf("0.381966"), lo + (hi - lo) * mp.mpf("0.618034")
        if f(a) < f(b): hi = b
        else: lo = a
    th = (lo + hi) / 2
    J_hom = core.info_from_conditional_det(SF, f(th))
    J_het = core.info_from_conditional_det(SF, core.conditional_det_general(Ss, SF, C, 0, 0))
    J_AD = core.info_from_conditional_det(SF, core.adesso_datta_min_det(Ss, SF, C))
    chi_q = core.info_from_conditional_det(SF, f(0))
    print(f"{name}: S = {float(core.entropy(core.sub(S,[0],n))):.2f}  I = {float(I):.2f}  chi(q) = {float(chi_q):.3f}  "
          f"J heterodyne = {float(J_het):.3f}  J optimal homodyne = {float(J_hom):.4f}  J Adesso-Datta = {float(J_AD):.4f}  discord = {float(I - J_AD):.3f}", flush=True)
    sens = [float(core.info_from_conditional_det(SF, f(th + mp.mpf(10) ** (-e)))) for e in (2, 4, 6, 8, 10, 12)]
    print("   J at angular error 1e-2, 1e-4, ..., 1e-12: " + " ".join(f"{x:.3f}" for x in sens), flush=True)
