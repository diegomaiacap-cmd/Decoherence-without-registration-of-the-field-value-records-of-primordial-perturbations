"""Appendix A: exact identity det(Sa + Sb) = Va Vb (ka - kb)^2 + 1/4 (sqrt(Va/Vb) + sqrt(Vb/Va))^2."""
import random
random.seed(1)
for _ in range(5):
    Va, Vb = random.uniform(0.1, 50), random.uniform(0.1, 50)
    ka, kb = random.uniform(-3, 1), random.uniform(-3, 1)
    A = [[Va, ka*Va], [ka*Va, ka*ka*Va + 1/(4*Va)]]
    B = [[Vb, kb*Vb], [kb*Vb, kb*kb*Vb + 1/(4*Vb)]]
    S = [[A[i][j] + B[i][j] for j in range(2)] for i in range(2)]
    det = S[0][0]*S[1][1] - S[0][1]**2
    rhs = Va*Vb*(ka-kb)**2 + 0.25*((Va/Vb)**0.5 + (Vb/Va)**0.5)**2
    print(f"det = {det:.10f}   identity = {rhs:.10f}")
