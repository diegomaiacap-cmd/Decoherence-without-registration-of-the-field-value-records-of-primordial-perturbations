"""
Closed-form predictions of the paper (H = 1, N counted from horizon exit).
"""
import math
import mpmath as mp
from .core import g


def nu(m2):
    """Super-Hubble index nu = sqrt(9/4 - m^2); 0 for heavy fields (Re nu = 0)."""
    x = mp.mpf(9) / 4 - mp.mpf(m2)
    return mp.sqrt(x) if x > 0 else mp.mpf(0)


def eigenmodes(ms2, me2, rho, Ne):
    """Mixing angle and eigen-masses of M = [[ms2, rho'], [rho', me2]], rho' = sqrt(Ne) rho."""
    ms2, me2, rho = mp.mpf(ms2), mp.mpf(me2), mp.mpf(rho)
    rp = mp.sqrt(Ne) * rho
    h = mp.sqrt((me2 - ms2) ** 2 / 4 + rp ** 2)
    mu1, mu2 = (ms2 + me2) / 2 - h, (ms2 + me2) / 2 + h
    theta = mp.atan2(2 * rp, me2 - ms2) / 2
    return theta, mu1, mu2, rp


def lnV(n_index, N):
    """ln of the super-Hubble variance V = Gamma(nu)^2 2^{2nu} e^{2 nu N} / (4 pi)."""
    return 2 * mp.log(mp.gamma(n_index)) + 2 * n_index * mp.log(2) - mp.log(4 * mp.pi) + 2 * n_index * N


def entanglement_rate(ms2, me2, rho, Ne):
    """dS(phi)/dN -> nu_1 + Re nu_2 (eigenmode indices)."""
    _, mu1, mu2, _ = eigenmodes(ms2, me2, rho, Ne)
    return nu(mu1) + nu(mu2)


def record_rate(ms2, me2, rho, Ne):
    """d chi_F/dN -> nu_1 - Re nu_2."""
    _, mu1, mu2, _ = eigenmodes(ms2, me2, rho, Ne)
    return nu(mu1) - nu(mu2)


def light_record(ms2, me2, rho, Ne, N):
    """Closed form of Section 4.3 for one spectator (light environment, pointer q).

    Returns (exact_formula, weak_mixing_approximation, Delta_a).
    """
    theta, mu1, mu2, rp = eigenmodes(ms2, me2, rho, Ne)
    s, c = mp.sin(theta), mp.cos(theta)
    kap = lambda m2: nu(m2) - mp.mpf(3) / 2
    D1 = kap(mu1) - kap(me2)
    Da = s ** 2 * kap(mu1) + c ** 2 * kap(mu2) - kap(me2)
    finite = -mp.log(1 - mp.mpf(1) / Ne) / 2
    n1, n2 = nu(mu1), nu(mu2)
    exact = mp.log(s * c * abs(D1 / Da)) + (lnV(n1, N) - lnV(n2, N)) / 2 + finite
    weak = mp.log(9 / rp) + (n1 - n2) * N + finite
    return exact, weak, Da


def heavy_record(ms2, me2, rho, Ne, N):
    """Closed form of Section 4.4: chi = g(1/2 sqrt(1 + 2 s'^2 V1 m_e^2 / Omega))."""
    theta, mu1, _, _ = eigenmodes(ms2, me2, rho, Ne)
    sp2 = mp.sin(theta) ** 2 / Ne
    n1 = nu(mu1)
    V1 = mp.exp(lnV(n1, N))
    Omega = mp.sqrt(mp.mpf(me2) - mp.mpf(9) / 4)
    return g(mp.sqrt(1 + 2 * sp2 * V1 * mp.mpf(me2) / Omega) / 2)


def turning_entropy_rate(m2, g_coupling, Ne):
    """Heuristic rate of Section 6.1: dS(u)/dN -> Re nu_eff - 1/2, m_eff^2 = m^2 + Ne g^2."""
    return nu(mp.mpf(m2) + Ne * mp.mpf(g_coupling) ** 2) - mp.mpf(1) / 2


def gradient_rate(me2):
    """Rate of Section 7.1 for a massless system with gradient-suppressed mixing: Re nu_e - 1/2."""
    return nu(me2) - mp.mpf(1) / 2


# ----------------------------------------------------------------------------
# Redundancy from the gravitational floor (Section 7.2)
# ----------------------------------------------------------------------------
def Xi_gravitational(N_minus_Nstar, r, P_zeta=2.2e-9):
    """Decoherence parameter of Burgess et al. 2023, eq. (4.19)."""
    return 1.7e-17 * (P_zeta / 2.2e-9) * (r / 1e-3) ** 2 * math.exp(3 * N_minus_Nstar)


def _g_float(nu_):
    a, b = nu_ + 0.5, nu_ - 0.5
    return a * math.log(a) - (b * math.log(b) if b > 0 else 0.0)


def redundancy(Xi, delta):
    """Exact R_delta for n independent Gaussian fragments sharing Xi (n cancels).

    For Xi >> 1, R_delta ~ (1.85 Xi)^delta with 1.85 = e^{2(1 - ln 2)}.
    """
    if Xi > 1e12:
        return (math.exp(2 * (1 - math.log(2))) * Xi) ** delta
    from scipy.optimize import brentq
    target = (1 - delta) * _g_float(0.5 * math.sqrt(1 + Xi))
    X = brentq(lambda X: _g_float(0.5 * math.sqrt(1 + X)) - target, 1e-300, Xi)
    return Xi / X
