"""
Core numerics: high-precision symplectic integration and Gaussian information measures.

Conventions
-----------
* de Sitter with H = 1; time is the number of e-folds N (absolute, starting at N = 0
  when the mode has k/a = k, i.e. deep inside the horizon). Horizon exit is at N* = ln k.
* Rescaled canonical variables for every field s:  q = a^{3/2} s,  p = a^{3/2} ds/dt.
  This is a local symplectic transformation, so all entropies are unchanged.
* Covariance matrices are ordered (q_1, ..., q_n, p_1, ..., p_n); the vacuum has
  symplectic eigenvalue 1/2.
* All arithmetic uses mpmath with 80 digits: squeezing reaches e^{3N}, and double
  precision fails after ~3 e-folds.
"""
import mpmath as mp

mp.mp.dps = 80

HALF = mp.mpf(1) / 2


# ----------------------------------------------------------------------------
# Symplectic integrator
# ----------------------------------------------------------------------------
def gauss_step(Phi, N, h, Afun):
    """One step of the 2-stage Gauss-Legendre method (order 4) for dPhi/dN = A(N) Phi.

    Gauss collocation preserves quadratic invariants exactly, hence Phi^T J Phi = J is kept
    up to rounding: the global state stays pure to ~1e-50.
    """
    s3 = mp.sqrt(3)
    c1, c2 = HALF - s3 / 6, HALF + s3 / 6
    a11, a12 = mp.mpf(1) / 4, mp.mpf(1) / 4 - s3 / 6
    a21, a22 = mp.mpf(1) / 4 + s3 / 6, mp.mpf(1) / 4
    A1, A2 = Afun(N + c1 * h), Afun(N + c2 * h)
    d = A1.rows
    big = mp.zeros(2 * d, 2 * d)
    for i in range(d):
        for j in range(d):
            big[i, j] = (1 if i == j else 0) - h * a11 * A1[i, j]
            big[i, d + j] = -h * a12 * A1[i, j]
            big[d + i, j] = -h * a21 * A2[i, j]
            big[d + i, d + j] = (1 if i == j else 0) - h * a22 * A2[i, j]
    R1, R2 = A1 * Phi, A2 * Phi
    K = mp.zeros(2 * d, Phi.cols)
    for col in range(Phi.cols):
        rhs = mp.matrix([R1[i, col] for i in range(d)] + [R2[i, col] for i in range(d)])
        sol = mp.lu_solve(big, rhs)
        for i in range(2 * d):
            K[i, col] = sol[i]
    K1 = mp.matrix([[K[i, c] for c in range(Phi.cols)] for i in range(d)])
    K2 = mp.matrix([[K[d + i, c] for c in range(Phi.cols)] for i in range(d)])
    return Phi + h / 2 * (K1 + K2)


def bunch_davies(n, k):
    """Covariance of n decoupled fields in the Bunch-Davies vacuum at N = 0 (k/a = k >> 1)."""
    w = mp.mpf(k)
    S = mp.zeros(2 * n, 2 * n)
    for i in range(n):
        S[i, i] = 1 / (2 * w)
        S[n + i, n + i] = w / 2 + 1 / (2 * w)
        S[i, n + i] = S[n + i, i] = -1 / (2 * w)
    return S


def evolve(Afun, n, k, times, dphase=mp.mpf("0.15"), hmax=mp.mpf("0.04")):
    """Evolve the BD vacuum with dz/dN = A(N) z; return [(N, Sigma)] at the requested absolute times.

    The step resolves the oscillation phase inside the horizon (dphase/omega) and is capped by hmax.
    """
    Phi = mp.eye(2 * n)
    N = mp.mpf(0)
    S0 = bunch_davies(n, k)
    out = []
    for Nt in times:
        Nt = mp.mpf(Nt)
        while N < Nt:
            w = k * mp.exp(-N)
            h = min(hmax, dphase / max(w, mp.mpf(1)), Nt - N)
            Phi = gauss_step(Phi, N, h, Afun)
            N += h
        out.append((N, Phi * S0 * Phi.T))
    return out


# ----------------------------------------------------------------------------
# Gaussian entropies and information
# ----------------------------------------------------------------------------
def J_matrix(m):
    J = mp.zeros(2 * m, 2 * m)
    for i in range(m):
        J[i, m + i] = 1
        J[m + i, i] = -1
    return J


def symplectic_eigenvalues(S):
    m = S.rows // 2
    ev = mp.eig(mp.mpc(0, 1) * J_matrix(m) * S, left=False, right=False)
    ev = sorted(abs(e) for e in ev)
    return [max(ev[2 * i], HALF) for i in range(m)]


def g(nu):
    """Entropy (nats) of a single-mode Gaussian state with symplectic eigenvalue nu."""
    if nu <= HALF + mp.mpf(10) ** (-60):
        return mp.mpf(0)
    return (nu + HALF) * mp.log(nu + HALF) - (nu - HALF) * mp.log(nu - HALF)


def entropy(S):
    return sum(g(x) for x in symplectic_eigenvalues(S))


def sub(S, idx, n):
    """Reduced covariance of the modes listed in idx (n = total number of modes)."""
    ii = list(idx) + [j + n for j in idx]
    return mp.matrix([[S[a, b] for b in ii] for a in ii])


def mutual_information(S, A, B, n):
    return entropy(sub(S, A, n)) + entropy(sub(S, B, n)) - entropy(sub(S, list(A) + list(B), n))


def holevo_quadrature(S, F, n, vec):
    """Information that fragment F holds about the quadrature x = vec . z of the full state.

    chi = S(F) - S(F | x), the conditional covariance being the Schur complement on x
    (ideal homodyne measurement of x). vec has length 2n in the (q..., p...) ordering.
    """
    ii = list(F) + [j + n for j in F]
    SF = sub(S, F, n)
    c = mp.matrix([[sum(S[a, b] * vec[b] for b in range(2 * n))] for a in ii])
    var = sum(vec[a] * S[a, b] * vec[b] for a in range(2 * n) for b in range(2 * n))
    return entropy(SF) - entropy(SF - (c * c.T) / var)


def unit(n, index):
    v = [mp.mpf(0)] * (2 * n)
    v[index] = mp.mpf(1)
    return v


def holevo_q(S, F, n, mode=0):
    """Record: information in fragment F about the field value q of `mode` (the system by default)."""
    return holevo_quadrature(S, F, n, unit(n, mode))


# ----------------------------------------------------------------------------
# Environment of N_e identical spectators: rebuild the full covariance
# ----------------------------------------------------------------------------
def helmert(Ne):
    """Orthogonal matrix whose first column is the collective mode (1,...,1)/sqrt(Ne)."""
    O = mp.zeros(Ne, Ne)
    for i in range(Ne):
        O[i, 0] = 1 / mp.sqrt(Ne)
    for a in range(1, Ne):
        for i in range(a):
            O[i, a] = 1 / mp.sqrt(a * (a + 1))
        O[a, a] = -a / mp.sqrt(a * (a + 1))
    return O


def full_covariance(S2, S1, Ne):
    """Covariance of (system, chi_1..chi_Ne) from the coupled pair (system, chi_+) and one free mode.

    S2 is ordered (q_sys, q_+, p_sys, p_+); S1 is (q, p) of a free spectator. The Ne-1 modes
    orthogonal to chi_+ are independent copies of the free mode.
    """
    n = Ne + 1
    Sm = mp.zeros(2 * n, 2 * n)
    for a in range(2):
        for b in range(2):
            Sm[a, b] = S2[a, b]
            Sm[n + a, n + b] = S2[2 + a, 2 + b]
            Sm[a, n + b] = S2[a, 2 + b]
            Sm[n + a, b] = S2[2 + a, b]
    for c in range(2, n):
        Sm[c, c] = S1[0, 0]
        Sm[n + c, n + c] = S1[1, 1]
        Sm[c, n + c] = Sm[n + c, c] = S1[0, 1]
    O = helmert(Ne)
    T = mp.zeros(2 * n, 2 * n)
    T[0, 0] = 1
    T[n, n] = 1
    for i in range(Ne):
        for a in range(Ne):
            T[1 + i, 1 + a] = O[i, a]
            T[n + 1 + i, n + 1 + a] = O[i, a]
    return T * Sm * T.T


# ----------------------------------------------------------------------------
# Two-mode (system, one fragment) measures: Gaussian discord and the resolution law
# ----------------------------------------------------------------------------
def two_mode_blocks(S, n, frag=1):
    """Return (Sigma_system, Sigma_fragment, C) with C = Cov(fragment, system), 2x2 each."""
    ii = [0, n, frag, n + frag]
    M = mp.matrix([[S[a, b] for b in ii] for a in ii])
    return M[0:2, 0:2], M[2:4, 2:4], M[2:4, 0:2]


def single_mode_entropy(Sigma2):
    return g(mp.sqrt(mp.det(Sigma2)))


def conditional_det_homodyne(Ss, SF, C, theta):
    v = mp.matrix([[mp.cos(theta)], [mp.sin(theta)]])
    c = C * v
    var = (v.T * Ss * v)[0]
    return mp.det(SF - c * c.T / var)


def conditional_det_general(Ss, SF, C, r, theta):
    """General-dyne measurement on the system with a pure seed of squeezing r and angle theta."""
    R = mp.matrix([[mp.cos(theta), -mp.sin(theta)], [mp.sin(theta), mp.cos(theta)]])
    seed = R * mp.matrix([[mp.exp(2 * r) / 2, 0], [0, mp.exp(-2 * r) / 2]]) * R.T
    return mp.det(SF - C * mp.inverse(Ss + seed) * C.T)


def info_from_conditional_det(SF, det_cond):
    return single_mode_entropy(SF) - g(mp.sqrt(det_cond))


def adesso_datta_min_det(Ss, SF, C):
    """Minimum conditional determinant of the fragment over all Gaussian measurements on the system.

    Closed form of Adesso & Datta, PRL 105, 030501 (2010), in the convention sigma = 2 Sigma
    (vacuum = identity); returned in our convention (vacuum det = 1/4).
    """
    a, b, c = 2 * SF, 2 * Ss, 2 * C
    A, B, Cc = mp.det(a), mp.det(b), mp.det(c)
    full = mp.matrix([[a[0, 0], a[0, 1], c[0, 0], c[0, 1]],
                      [a[1, 0], a[1, 1], c[1, 0], c[1, 1]],
                      [c[0, 0], c[1, 0], b[0, 0], b[0, 1]],
                      [c[0, 1], c[1, 1], b[1, 0], b[1, 1]]])
    D = mp.det(full)
    if (D - A * B) ** 2 <= (1 + B) * Cc ** 2 * (A + D):
        E = (2 * Cc ** 2 + (B - 1) * (D - A) + 2 * abs(Cc) * mp.sqrt(Cc ** 2 + (B - 1) * (D - A))) / (B - 1) ** 2
    else:
        E = (A * B - Cc ** 2 + D - mp.sqrt(Cc ** 4 + (D - A * B) ** 2 - 2 * Cc ** 2 * (A * B + D))) / (2 * B)
    return E / 4


def resolution_law(Ss, SF, C, v):
    """Resolution-law parameters for a measured system quadrature v = (v_q, v_p).

    A = Sigma_system, B = A - C^T Sigma_F^{-1} C. Returns (lambda_max, lambda_min, t_v, J_law), with
    J_law = 1/2 ln[(lambda_max + lambda_min t^2)/(1 + t^2)]. The exact Holevo value differs from
    J_law by a correction c with 0 <= c <= 1 - ln 2 (see Section 4.7 of the paper).
    """
    A = Ss
    B = Ss - C.T * mp.inverse(SF) * C
    E, V = mp.eig(mp.inverse(B) * A)
    order = sorted(range(2), key=lambda j: mp.re(E[j]))
    lmin, lmax = mp.re(E[order[0]]), mp.re(E[order[1]])
    e1 = mp.matrix([[mp.re(V[0, order[1]])], [mp.re(V[1, order[1]])]])
    e2 = mp.matrix([[mp.re(V[0, order[0]])], [mp.re(V[1, order[0]])]])
    e1 = e1 / mp.sqrt((e1.T * B * e1)[0])
    e2 = e2 / mp.sqrt((e2.T * B * e2)[0])
    basis = mp.matrix([[e1[0], e2[0]], [e1[1], e2[1]]])
    coef = mp.inverse(basis) * mp.matrix([[v[0]], [v[1]]])
    t = abs(coef[1] / coef[0])
    J = mp.log((lmax + lmin * t ** 2) / (1 + t ** 2)) / 2
    return lmax, lmin, t, J
