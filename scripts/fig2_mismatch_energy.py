"""Lowest RNA-RNA mismatch penalty at each position of miR-141-3p."""
import sys

import _style  # noqa: F401
import matplotlib.pyplot as plt

import probemux as pm

target = pm.get("hsa-miR-141-3p").sequence
probe = pm.reverse_complement(target)
fig, ax = plt.subplots(figsize=(6, 4), layout="constrained")
seen = set()
for i, (base, y) in enumerate(zip(target, pm.lowest_by_position(target)), 1):
    wobble = any((probe[-i], b) in pm.PAIRS for b in "ACGU" if b != base)
    label = "one change leaves a G\u00b7U wobble" if wobble else "no change can pair"
    ax.bar(i, y, color="#C2443A" if wobble else "#4C6B8A", hatch="///" if wobble else "",
           edgecolor="white", label=None if label in seen else label)
    seen.add(label)
ax.axhline(0, color="black", lw=0.8)
ax.set_xticks(range(1, len(target) + 1), [f"{b}\n{i}" for i, b in enumerate(target, 1)])
ax.set_xlabel("position in hsa-miR-141-3p (5' to 3')")
ax.set_ylabel("lowest penalty $\\Delta\\Delta G$ (kcal/mol)")
ax.set_title("RNA\u2013RNA mismatch penalty by position (not PNA)")
fig.legend(loc="outside lower center", ncols=2)
fig.savefig(sys.argv[1] if len(sys.argv) > 1 else "figures/fig2_mismatch_energy.png")
