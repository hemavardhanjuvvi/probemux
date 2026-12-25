"""Probe length against capture of miR-141-3p and of its single-mismatch variants."""
import statistics
import sys

import _style  # noqa: F401
import matplotlib.pyplot as plt

import probemux as pm

CONC = 1e-15  # mol/L
# Assumed: 1.5 mm radius, 50 uL, 60 min, stirred, 1e12 probes/cm^2, kon 1e6 /(M s)
assay = pm.Assay(radius_m=1.5e-3, volume_m3=50e-9, seconds=3600.0, stirred=True)
target = pm.get("hsa-miR-141-3p").sequence


def capture(probe, seq, lab=assay):
    return 100 * pm.captured_fraction(CONC, pm.net_dg(probe, seq, False), lab)


singles = pm.scan(target)
lengths = range(8, len(target) + 1)
matched, mismatched = [], []
for size in lengths:
    own, off = [], []
    for i in range(len(target) - size + 1):
        probe = pm.reverse_complement(target[i:i + size])
        own.append(capture(probe, target))
        off += [capture(probe, v.sequence) for v in singles if i < v.positions[0] <= i + size]
    matched.append(statistics.median(own))
    mismatched.append(statistics.median(off))
    print(f"{size:2d} bases: matched {matched[-1]:5.1f}%  one mismatch {mismatched[-1]:5.1f}%")

full = pm.reverse_complement(target)
for label, lab in (("stirred", assay), ("still", pm.Assay(1.5e-3, 50e-9, 3600.0)),
                   ("stirred, 10 min wash", pm.Assay(1.5e-3, 50e-9, 3600.0, stirred=True,
                                                    wash_seconds=600.0))):
    own = capture(full, target, lab)
    ratios = [100 * capture(full, v.sequence, lab) / own for v in singles]
    print(f"full length, {label}: matched {own:.1f}% of the sample; "
          f"mismatch/match median {statistics.median(ratios):.1f}%, lowest {min(ratios):.1f}%")

fig, ax = plt.subplots(figsize=(6, 4), layout="constrained")
ax.fill_between(lengths, mismatched, matched, color="#4C6B8A", alpha=0.12, lw=0)
ax.plot(lengths, matched, color="#4C6B8A", marker="o", lw=2, label="matched target")
ax.plot(lengths, mismatched, color="#C2443A", marker="s", ls="--", lw=2,
        label="one mismatch under the probe")
ax.set_xticks(range(8, 23, 2))
ax.set_ylim(-4, 108)
ax.set_xlabel("probe length (bases)")
ax.set_ylabel("molecules captured (% of sample)")
ax.set_title("Only short probes tell a single mismatch apart")
fig.legend(loc="outside lower center", ncols=2)
fig.savefig(sys.argv[1] if len(sys.argv) > 1 else "figures/fig4_probe_length.png")
