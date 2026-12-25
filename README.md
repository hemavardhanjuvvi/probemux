# ProbeMux

A small, uncalibrated model of microRNA probe hybridisation: RNA–RNA duplex energies
(from [ViennaRNA](https://www.tbi.univie.ac.at/RNA/)), capture from a finite sample at a disc
electrode, and a search for shorter probes that separate close relatives.

**It does not reproduce published PNA sensor data.** Use it to see which simple assumptions
break, not to predict how a sensor will behave.

## Comparison with data

![Model against measured mismatch signals](figures/fig1_model_vs_measured.png)

*Model points are medians over every possible substitution; bars span the 5th to 95th
percentile.*

A PNA sensor for hsa-miR-141 gave 70%, 40% and 15% of the full signal for targets with one,
two and three mismatches (Barman *et al.* 2024). The model does not follow this:

- **Equilibrium occupancy at a fixed concentration.** The computed Kd of the matched 22-base RNA
  duplex is about 10⁻²⁶ M, so the formula gives a full surface anywhere from 0.01 to 100 fM. All 66 possible single
  mismatches then give about 100%, against 70% measured. For three mismatches the range is
  wide enough to include the measured 15%, but the median is still near 100%.
- **Dilute-limit formula,** `exp(-ΔΔG/RT)`. It holds only when the concentration is far below
  Kd, which is not the case here. Its median for one mismatch is about 0.1%.
- **Finite sample.** The surface cannot really fill: 50 µL at 1 fM holds about 30,000 molecules,
  against some 7 × 10¹⁰ probe sites on a 1.5 mm radius disc (assuming 10¹² probes/cm²). Counting
  molecules instead does not rescue the model. A full-length probe captures all 66 single
  mismatches as well as the match, whether the liquid is still or stirred, and after a
  10-minute wash.

This comparison assumes a full-length probe, RNA–RNA energies and 37 °C. The mismatch
sequences used in the paper are not known here, which is why the model is shown as a range.
PNA–RNA energies and the redox readout are not modelled.

**What would fit?** Run backwards, the occupancy formula matches the three signals to within 2
percentage points if each mismatch costs about 0.7 kcal/mol (`probemux fit 70 40 15`). The median
RNA–RNA penalty is 4.4. That is two fitted parameters on three points, so it describes the gap
and does not explain it.

## Shorter probes

![Capture against probe length](figures/fig4_probe_length.png)

*Medians over every probe position and substitution, for 1 fM in 50 µL, stirred, 60 min.*

In this model a full-length probe binds too tightly to tell relatives apart. Separation appears
only where Kd is near the effective probe concentration (about 2 nM here), at 11 to 13 bases.
For miR-141-3p against the rest of its family:

| Probe | Captures miR-141-3p | Captures its worst relative |
|---|---|---|
| full length, 22 bases | 99.98% | 99.98% |
| best window, `AUCUUUACCAGA` | 57% | 12% |

The best length stayed at 11 or 12 bases when probe density was changed tenfold either way, and at 25 °C,
0.15 M salt, a slower binding rate, still liquid or a 10-minute wash. The best window moved by a
base or so. PNA binds RNA more tightly, so its best length would differ.

## Use

```bash
pip install -e ".[figures]"
probemux scan hsa-miR-141-3p
probemux crosstalk hsa-miR-141-3p hsa-miR-21-5p --against hsa-miR-200a-3p
probemux transport --conc 10 --radius 1.5 --minutes 60 --volume 50
probemux capture hsa-miR-141-3p --against hsa-miR-200a-3p --conc 1000 --radius 1.5 --minutes 60 --volume 50
probemux design hsa-miR-141-3p --against hsa-miR-200a-3p hsa-miR-200b-3p hsa-miR-200c-3p hsa-miR-429-3p \
    --conc 1000 --radius 1.5 --minutes 60 --volume 50 --stirred
probemux fit 70 40 15
python scripts/fig1_model_vs_measured.py
```

- For a microRNA outside the bundled set, download
  [`mature.fa`](https://www.mirbase.org/download/mature.fa) and put `--mirbase mature.fa` before
  the command: `probemux --mirbase mature.fa scan mmu-miR-1a-3p`.
- **`scan`**: lowest mismatch penalty at each position ([figure](figures/fig2_mismatch_energy.png)).
- **`crosstalk`**: energy of each full-length probe against each target.
- **`transport`**: expected arrivals in still liquid ([figure](figures/fig3_arrivals.png)). You
  supply the electrode radius and incubation time.
- **`capture`**: share of the sample captured, for each target. Add `--wash`, `--stirred` or
  `--probe`.
- **`design`**: every probe window, ranked by target captured minus worst off-target captured.
- **`fit`**: penalty per mismatch implied by measured signals.

Targets can be miRNA names or plain sequences. Every command takes `--json`, and all but
`transport` take `--temperature` and `--salt`. Concentrations are in aM.

## Limitations

- **RNA–RNA, not PNA–RNA.** Mismatch penalties depend on the chemistry at the mismatch. For
  example, A→G is cheap here because it leaves a G·U wobble; PNA normally carries T, not U.
- **Energies are not signals.** A large gap in the crosstalk table does not show that an assay
  is specific.
- **Assumed inputs.** Probe density (10¹² per cm²) and binding rate (10⁶ M⁻¹s⁻¹, the same for every
  target) are assumptions; set your own with `--density` and `--kon`.
- **Each target is alone.** Targets do not compete for probes, and nothing binds non-specifically.
- **Arrivals are idealised.** They assume a flat disc, no stirring, capture of every arrival and
  a diffusion coefficient of 1.2 × 10⁻¹⁰ m²/s. A low count does not contradict a reported
  detection limit, which depends on conditions not modelled here.

## Method

Matched and mismatched full-length duplexes are scored end to end; other targets use the best
alignment from ViennaRNA's `duplexfold`. Energies and binding constants always share one
temperature, 37 °C by default. `capture` and `design` use `duplexfold` throughout and subtract the
energy of unfolding each strand. Capture solves reversible binding between a finite number of
molecules and sites, slowed by the average Shoup–Szabo arrival rate; washing assumes no
rebinding.

The tests check matched duplexes against hand sums of the Turner 2004 stacks, arrivals against
their short- and long-time limits, and capture against numerical integration.

## References

- S. C. Barman *et al.*, *ACS Materials Lett.* 6, 837 (2024). [doi:10.1021/acsmaterialslett.3c01225](https://doi.org/10.1021/acsmaterialslett.3c01225)
- D. Shoup and A. Szabo, *J. Electroanal. Chem.* 140, 237–245 (1982)
- R. Lorenz *et al.*, *Algorithms Mol. Biol.* 6, 26 (2011) (ViennaRNA)
- Sequences: [miRBase](https://www.mirbase.org/), accessions in `src/probemux/sequences.py`

MIT licence.
