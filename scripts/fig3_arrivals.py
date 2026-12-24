"""Expected diffusive arrivals in 60 minutes for three assumed disc radii."""
import sys

import _style  # noqa: F401
import matplotlib.pyplot as plt

import probemux as pm

conc = [10 ** (k / 10) for k in range(-10, 31)]  # aM
fig, ax = plt.subplots(figsize=(6, 4), layout="constrained")
for r, colour, ls in ((0.05, "#757575", ":"), (0.5, "#5F7F9E", "--"), (1.5, "#1F4E79", "-")):
    per_am = pm.arrivals(1e-18, r * 1e-3, 3600.0)
    ax.loglog(conc, [per_am * c for c in conc], color=colour, ls=ls, lw=2, label=f"{r:g} mm radius")
    print(f"{r:g} mm: {per_am:.3g} arrivals per aM")
ax.axhline(1, color="#C2443A", lw=1)
ax.text(1000, 0.75, "one molecule", color="#C2443A", ha="right", va="top", fontsize=9)
ax.set_xticks([0.1, 1, 10, 100, 1000], ["0.1", "1", "10", "100", "1000"])
ax.set_yticks([0.01, 1, 100, 10000], ["0.01", "1", "100", "10k"])
ax.set_xlabel("target concentration (aM)")
ax.set_ylabel("expected arrivals in 60 min")
ax.set_title("Diffusive arrivals: still liquid, assumed electrode sizes")
fig.legend(loc="outside lower center", ncols=3)
fig.savefig(sys.argv[1] if len(sys.argv) > 1 else "figures/fig3_arrivals.png")
