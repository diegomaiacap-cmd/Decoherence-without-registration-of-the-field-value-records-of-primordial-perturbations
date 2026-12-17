"""Section 6.2: partial information plot with the pointer q (Ne = 12, N = 12)."""
import os, sys, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import mpmath as mp
from gaussian_records import core, models, analytic
RESULTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
os.makedirs(RESULTS, exist_ok=True)

Ne, n, N = 12, 13, 12
cases = {"heavy_constant": models.constant_mixing("0.04", "4", "0.1", Ne, 50, [N])[0],
         "light_constant": models.constant_mixing("0.04", "0.25", "0.03", Ne, 50, [N])[0],
         "light_turning": models.turning("0.25", "0.1", Ne, 60, [N])[0]}
out = {}
for name, S in cases.items():
    Ssys = float(core.entropy(core.sub(S, [0], n)))
    chi = [float(core.holevo_q(S, list(range(1, 1+f)), n)) for f in range(1, Ne+1)]
    out[name] = dict(S_system=Ssys, chi=chi)
    print(f"{name}: S = {Ssys:.2f}, chi_1 = {chi[0]:.2f}, chi_1/S = {chi[0]/Ssys:.3f}; chi_f = " + " ".join(f"{c:.2f}" for c in chi), flush=True)
json.dump(out, open(os.path.join(RESULTS, "05_partial_information.json"), "w"), indent=1)
