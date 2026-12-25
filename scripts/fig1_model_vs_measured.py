"""Model against published one-, two- and three-mismatch signals (miR-141, PNA)."""
import statistics
import sys

import _style  # noqa: F401
import matplotlib.pyplot as plt

import probemux as pm

# Barman et al., ACS Mater. Lett. 2024, doi:10.1021/acsmaterialslett.3c01225
MEASURED = {1: 70, 2: 40, 3: 15}
CONC = 1e-15  # mol/L, an arbitrary choice

target = pm.get("hsa-miR-141-3p").sequence
dg = pm.duplex_dg(pm.reverse_complement(target), target)


def summary(values):
    v = sorted(100 * x for x in values)
    return statistics.median(v), v[int(0.05 * len(v))], v[int(0.95 * len(v))]


equilibrium, dilute = {}, {}
for n, measured in MEASURED.items():
    ddg = [v.ddg for v in pm.scan(target, n)]
    equilibrium[n] = summary(pm.occupancy_ratio(d, CONC, dg) for d in ddg)
    dilute[n] = summary(pm.dilute_limit_ratio(d) for d in ddg)
    low = min(pm.occupancy_ratio(d, 1e-17, dg) for d in ddg)
    print(f"{n}: measured {measured}%  equilibrium median {equilibrium[n][0]:.1f}% "
          f"(5-95% {equilibrium[n][1]:.1f} to {equilibrium[n][2]:.1f})  dilute-limit median "
          f"{dilute[n][0]:.2g}% (5-95% {dilute[n][1]:.2g} to {dilute[n][2]:.2g})  "
          f"lowest equilibrium value at 0.01 fM {100 * low:.3g}%")

fig, ax = plt.subplots(figsize=(6, 4), layout="constrained")
for data, dx, label, style in (
    (equilibrium, -0.12, "model: equilibrium at 1 fM", {"color": "#4C6B8A", "marker": "s"}),
    (dilute, 0.12, "model: dilute-limit formula", {"color": "#6B6B6B", "marker": "^"}),
):
    mid = [data[n][0] for n in data]
    err = [[m - data[n][1] for m, n in zip(mid, data)], [data[n][2] - m for m, n in zip(mid, data)]]
    ax.errorbar([n + dx for n in data], mid, yerr=err, ls="", capsize=3, label=label, **style)
ax.plot(list(MEASURED), list(MEASURED.values()), color="#C2443A", marker="o", lw=2,
        label="measured (Barman et al. 2024)")
ax.set_xticks([1, 2, 3])
ax.set_xlim(0.6, 3.4)
ax.set_ylim(-4, 108)
ax.set_xlabel("mismatches in the target")
ax.set_ylabel("signal relative to miR-141 (%)")
ax.set_title("The model does not follow the measured mismatch signals")
fig.legend(loc="outside lower center", ncols=1)
fig.savefig(sys.argv[1] if len(sys.argv) > 1 else "figures/fig1_model_vs_measured.png")
