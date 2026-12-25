# ProbeMux

A small, uncalibrated model of microRNA probe hybridisation: RNA–RNA duplex energies
(from [ViennaRNA](https://www.tbi.univie.ac.at/RNA/)), equilibrium surface occupancy, and
diffusive arrivals at a disc electrode.

**It does not reproduce published PNA sensor data.** Use it to see which simple assumptions
break, not to predict how a sensor will behave.

## Comparison with data

![Model against measured mismatch signals](figures/fig1_model_vs_measured.png)

*Model points are medians over every possible substitution; bars span the 5th to 95th
percentile.*

A PNA sensor for hsa-miR-141 gave 70%, 40% and 15% of the full signal for targets with one,
two and three mismatches (Barman *et al.* 2024). The model does not follow this:

- **Equilibrium occupancy.** The computed Kd of the matched 22-base RNA duplex is about
  10⁻²⁶ M, so the surface is full anywhere from 0.01 to 100 fM. All 66 possible single
  mismatches then give about 100%, against 70% measured. For three mismatches the range is
  wide enough to include the measured 15%, but the median is still near 100%.
- **Dilute-limit formula,** `exp(-ΔΔG/RT)`. It holds only when the concentration is far below
  Kd, which is not the case here. Its median for one mismatch is about 0.1%.

This comparison assumes a full-length probe, RNA–RNA energies and 37 °C. The mismatch
sequences used in the paper are not known here, which is why the model is shown as a range.
Binding kinetics, washing, PNA–RNA energies and the redox readout are not modelled.

## Use

```bash
pip install -e ".[figures]"
probemux scan hsa-miR-141-3p
probemux crosstalk hsa-miR-141-3p hsa-miR-21-5p --against hsa-miR-200a-3p
probemux transport --conc 10 --radius 1.5 --minutes 60 --volume 50
python scripts/fig1_model_vs_measured.py
```

- For a microRNA outside the bundled set, download
  [`mature.fa`](https://www.mirbase.org/download/mature.fa) and put `--mirbase mature.fa` before
  the command: `probemux --mirbase mature.fa scan mmu-miR-1a-3p`.
- **`scan`**: lowest mismatch penalty at each position ([figure](figures/fig2_mismatch_energy.png)).
- **`crosstalk`**: energy of each full-length probe against each target.
- **`transport`**: expected arrivals in still liquid ([figure](figures/fig3_arrivals.png)). You
  supply the electrode radius and incubation time.

## Limitations

- **RNA–RNA, not PNA–RNA.** Mismatch penalties depend on the chemistry at the mismatch. For
  example, A→G is cheap here because it leaves a G·U wobble; PNA normally carries T, not U.
- **Energies are not signals.** A large gap in the crosstalk table does not show that an assay
  is specific.
- **Arrivals are idealised.** They assume a flat disc, no stirring, capture of every arrival and
  a diffusion coefficient of 1.2 × 10⁻¹⁰ m²/s. A low count does not contradict a reported
  detection limit, which depends on conditions not modelled here.

## Method

Matched and mismatched full-length duplexes are scored end to end; other targets use the best
alignment from ViennaRNA's `duplexfold`. Energies and binding constants are both at 37 °C.
Arrivals integrate the Shoup–Szabo transient flux. The tests check matched duplexes against hand
sums of the Turner 2004 stacks, and arrivals against their short- and long-time limits.

## References

- S. C. Barman *et al.*, *ACS Materials Lett.* 6, 837 (2024). [doi:10.1021/acsmaterialslett.3c01225](https://doi.org/10.1021/acsmaterialslett.3c01225)
- D. Shoup and A. Szabo, *J. Electroanal. Chem.* 140, 237–245 (1982)
- R. Lorenz *et al.*, *Algorithms Mol. Biol.* 6, 26 (2011) (ViennaRNA)
- Sequences: [miRBase](https://www.mirbase.org/), accessions in `src/probemux/sequences.py`

MIT licence.
