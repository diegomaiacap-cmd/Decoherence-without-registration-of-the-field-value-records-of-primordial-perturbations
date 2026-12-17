"""Section 7.2: redundancy of CMB-mode records from the gravitational decoherence floor."""
import os, sys, math
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from scipy.optimize import brentq
from gaussian_records import analytic
print("check of the asymptotic form R ~ (1.85 Xi)^delta at Xi = 1e10:", round(analytic.redundancy(1e10, 0.1), 2), "vs", round((1.85e10) ** 0.1, 2))
print(" r      Xi=1 at   R0.1=2 at  R0.1=10 at   R0.1(end)   R0.01(end)   purity(end)")
for r in (1e-1, 1e-3, 1e-5):
    Xi = lambda dN: analytic.Xi_gravitational(dN, r)
    N1 = brentq(lambda d: Xi(d) - 1, 0, 60)
    N2 = brentq(lambda d: analytic.redundancy(Xi(d), 0.1) - 2, N1, 60)
    N10 = brentq(lambda d: analytic.redundancy(Xi(d), 0.1) - 10, N1, 60)
    print(f"{r:.0e}  {N1:7.2f}   {N2:9.2f}   {N10:9.2f}   {analytic.redundancy(Xi(50), 0.1):10.3g}   {analytic.redundancy(Xi(50), 0.01):9.3g}   {1/math.sqrt(1+Xi(50)):.2g}")
