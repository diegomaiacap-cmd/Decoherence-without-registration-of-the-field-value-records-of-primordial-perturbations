"""Figures 1-3 of the paper. Run 04_turning_coupling.py and 05_partial_information.py first."""
import os, sys, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from gaussian_records import core, models
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "..", "results")
BLUE, ORANGE, AQUA, T1, T2 = "#257de0", "#f47230", "#00b894", "#191919", "#666666"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": "#bbbbbb", "xtick.color": T2, "ytick.color": T2,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                     "grid.color": "#ececec", "lines.linewidth": 2})
def label(ax, x, y, t): ax.annotate(t, (x, y), xytext=(4, 0), textcoords="offset points", color=T1, va="center", fontsize=9)

# Figure 1: constant mixing, Ne = 6
offs = list(range(-1, 13)); n = 7
fig, axs = plt.subplots(1, 2, figsize=(9, 3.4))
for ax, (me2, rho, title) in zip(axs, [("0.25", "0.03", "Light spectator (m_e = 0.5H)"), ("4", "0.15", "Heavy spectator (m_e = 2H)")]):
    Ss = models.constant_mixing("0.04", me2, rho, 6, 50, offs)
    S = [float(core.entropy(core.sub(X, [0], n))) for X in Ss]; c = [float(core.holevo_q(X, [1], n)) for X in Ss]
    ax.plot(offs, S, color=BLUE); ax.plot(offs, c, color=ORANGE); label(ax, offs[-1], S[-1], "S(φ)"); label(ax, offs[-1], c[-1], "χ₁")
    ax.set_title(title, fontsize=10, loc="left"); ax.set_xlabel("e-folds after horizon exit"); ax.set_xlim(-1, 14.5)
axs[0].set_ylabel("nats"); fig.tight_layout(); fig.savefig(os.path.join(RES, "fig1.png"), dpi=200, facecolor="white")

# Figure 2: turning coupling
tl = json.load(open(os.path.join(RES, "04_turning_timelines.json")))
fig, axs = plt.subplots(1, 2, figsize=(9, 3.4))
for ax, key, title in [(axs[0], "heavy", "Heavy spectator: recoherence"), (axs[1], "light", "Light spectator: no recoherence")]:
    N = [r["N"] for r in tl[key]]; S = [r["S"] for r in tl[key]]; c = [r["chi1"] for r in tl[key]]
    ax.plot(N, S, color=BLUE); ax.plot(N, c, color=ORANGE); label(ax, N[-1], S[-1], "S(u)"); label(ax, N[-1], c[-1], "χ₁")
    ax.set_title(title, fontsize=10, loc="left"); ax.set_xlabel("e-folds after horizon exit"); ax.set_xlim(-2, 20.5)
axs[0].set_ylabel("nats"); fig.tight_layout(); fig.savefig(os.path.join(RES, "fig2.png"), dpi=200, facecolor="white")

# Figure 3: partial information
pi = json.load(open(os.path.join(RES, "05_partial_information.json")))
fig, ax = plt.subplots(figsize=(6, 3.8))
for key, col, name in [("heavy_constant", BLUE, "heavy, constant mixing"), ("light_constant", ORANGE, "light, constant mixing"), ("light_turning", AQUA, "light, turning coupling")]:
    d = pi[key]; m = len(d["chi"])
    ax.plot([0] + [(i + 1) / m for i in range(m)], [0] + [c / d["S_system"] for c in d["chi"]], color=col, marker="o",
            markersize=4.5, markeredgecolor="white", markeredgewidth=1.2, label=name)
ax.axhline(0.9, color=T2, lw=1, ls=(0, (4, 3))); ax.text(0.45, 0.86, "90% of system entropy", color=T2, fontsize=8.5)
ax.set_xlabel("measured fraction of the environment (f / N_e)"); ax.set_ylabel("χ_f / S(system)"); ax.set_ylim(0, 1.05); ax.set_xlim(0, 1.02)
ax.legend(frameon=False, fontsize=8.5, loc="center right"); fig.tight_layout(); fig.savefig(os.path.join(RES, "fig3.png"), dpi=200, facecolor="white")
print("figures written to results/")
