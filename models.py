"""
The three system-environment models of the paper.

All of them reduce to a coupled pair (system, collective mode chi_+) plus Ne-1 free spectators,
because with equal couplings the system only couples to chi_+ = sum_j chi_j / sqrt(Ne).

1. constant_mixing : L contains -rho phi chi_j (Sections 2-5).
2. turning         : L contains  g u' sum_j sigma_j, u massless (Section 6).
3. gradient_mixing : time-dependent mixing rho_* / (1 + (aH/k)^2), massless system (Section 7.1).
"""
import mpmath as mp
from .core import evolve, full_covariance

THREE_HALVES = mp.mpf(3) / 2


def _A_mass(M_of_N, n, k):
    """Generator for dq = 1.5 q + p,  dp = -1.5 p - (k^2/a^2 + M(N)) q."""
    def Afun(N):
        M = M_of_N(N)
        w2 = (k * mp.exp(-N)) ** 2
        A = mp.zeros(2 * n, 2 * n)
        for i in range(n):
            A[i, i] = THREE_HALVES
            A[i, n + i] = 1
            A[n + i, n + i] = -THREE_HALVES
            for j in range(n):
                A[n + i, j] = -(M[i][j] + (w2 if i == j else 0))
        return A
    return Afun


def constant_mixing(ms2, me2, rho, Ne, k, offsets):
    """Full covariances at N = ln k + offset, for the constant linear-mixing model."""
    ms2, me2, rho = mp.mpf(ms2), mp.mpf(me2), mp.mpf(rho)
    rp = mp.sqrt(Ne) * rho
    times = [mp.log(k) + mp.mpf(x) for x in offsets]
    pair = evolve(_A_mass(lambda N: [[ms2, rp], [rp, me2]], 2, k), 2, k, times)
    free = evolve(_A_mass(lambda N: [[me2]], 1, k), 1, k, times)
    return [full_covariance(S2, S1, Ne) for (_, S2), (_, S1) in zip(pair, free)]


def gradient_mixing(me2, rho_star, Ne, k, offsets, ms2=0, suppressed=True):
    """Massless system with mixing rho_*/(1 + (aH/k)^2) (or constant if suppressed=False)."""
    me2, rho_star, ms2 = mp.mpf(me2), mp.mpf(rho_star), mp.mpf(ms2)
    rp = mp.sqrt(Ne) * rho_star
    Nc = mp.log(k)
    times = [Nc + mp.mpf(x) for x in offsets]
    rho_eff = (lambda N: rp / (1 + mp.exp(2 * (N - Nc)))) if suppressed else (lambda N: rp)
    pair = evolve(_A_mass(lambda N: [[ms2, rho_eff(N)], [rho_eff(N), me2]], 2, k), 2, k, times)
    free = evolve(_A_mass(lambda N: [[me2]], 1, k), 1, k, times)
    return [full_covariance(S2, S1, Ne) for (_, S2), (_, S1) in zip(pair, free)]


def _A_turning(gp, m2, k):
    """Generator for the turning coupling, ordering (q_u, q_+, p_u, p_+):
       dq_u = p_u - g' q_+ + 1.5 q_u ;  dq_+ = p_+ + 1.5 q_+
       dp_u = -(k/a)^2 q_u - 1.5 p_u ;  dp_+ = g' p_u - (g'^2 + m^2 + (k/a)^2) q_+ - 1.5 p_+
    """
    def Afun(N):
        w2 = (k * mp.exp(-N)) ** 2
        A = mp.zeros(4, 4)
        A[0, 0] = THREE_HALVES; A[0, 2] = 1; A[0, 1] = -gp
        A[1, 1] = THREE_HALVES; A[1, 3] = 1
        A[2, 0] = -w2; A[2, 2] = -THREE_HALVES
        A[3, 2] = gp; A[3, 1] = -(gp ** 2 + m2 + w2); A[3, 3] = -THREE_HALVES
        return A
    return Afun


def turning(m2, g_coupling, Ne, k, offsets):
    """Full covariances for the turning (derivative) coupling, system = massless u."""
    m2, gc = mp.mpf(m2), mp.mpf(g_coupling)
    gp = mp.sqrt(Ne) * gc
    times = [mp.log(k) + mp.mpf(x) for x in offsets]
    pair = evolve(_A_turning(gp, m2, k), 2, k, times)
    free = evolve(_A_mass(lambda N: [[m2]], 1, k), 1, k, times)
    return [full_covariance(S2, S1, Ne) for (_, S2), (_, S1) in zip(pair, free)]
