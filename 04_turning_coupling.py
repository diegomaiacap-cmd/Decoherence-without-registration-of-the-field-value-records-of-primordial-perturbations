"""Section 6.1: turning coupling. Recoherence (heavy), entropy rate, frozen record and reverse information."""
import os, sys, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import mpmath as mp
from gaussian_records import core, models, analytic
RESULTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
os.makedirs(RESULTS, exist_ok=True)

Ne, k, n = 6, 60, 7
offs = [x / 2 for x in range(-4, 37)]
out = {}
for label, m2, gc in (("heavy", "4", "0.3"), ("light", "0.25", "0.1")):
    Ss = models.turning(m2, gc, Ne, k, offs)
    tl = [dict(N=x, S=float(core.entropy(core.sub(S, [0], n))), chi1=float(core.holevo_q(S, [1], n))) for x, S in zip(offs, Ss)]
    out[label] = tl
    peak = max(tl, key=lambda r: r["S"])
    print(f"{label}: S(u) peak {peak['S']:.4f} at N = {peak['N']}, final S {tl[-1]['S']:.4f}, max chi1 {max(r['chi1'] for r in tl):.4f}, final chi1 {tl[-1]['chi1']:.4f}", flush=True)
    print(f"   late entropy rate {(tl[-1]['S'] - tl[-9]['S'])/4:.4f}  vs  Re nu_eff - 1/2 = {float(analytic.turning_entropy_rate(m2, gc, Ne)):.4f}")
json.dump(out, open(os.path.join(RESULTS, "04_turning_timelines.json"), "w"), indent=1)
# rate check at m = H
S12, S18 = models.turning("1", "0.1", Ne, k, [16, 18])
print(f"m = H: rate {float((core.entropy(core.sub(S18,[0],n)) - core.entropy(core.sub(S12,[0],n)))/2):.4f} vs {float(analytic.turning_entropy_rate('1', '0.1', Ne)):.4f}")
# frozen record scan
print("frozen record (N = 12 -> 18):")
for m2, gc in (("1", "0.01"), ("1", "0.05"), ("1", "0.1"), ("1", "0.2"), ("0.64", "0.1"), ("1.44", "0.1"), ("1.96", "0.1")):
    a, b = models.turning(m2, gc, Ne, k, [12, 18])
    print(f"  m2 = {m2:4}  g = {gc:4}: chi1 = {float(core.holevo_q(a,[1],n)):.5f} -> {float(core.holevo_q(b,[1],n)):.5f}", flush=True)
# information that u holds about one spectator (reverse direction)
S = models.turning("0.25", "0.1", Ne, k, [12])[0]
print(f"u about one spectator (m = 0.5H, N = 12): {float(core.holevo_q(S, [0], n, mode=1)):.3f} nat")
