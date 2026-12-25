"""Probe-by-target table of duplex energies (RNA-RNA).

A gap between energies is not a prediction of assay specificity.
"""

from __future__ import annotations

from .thermo import STANDARD, Conditions, duplex_dg, reverse_complement, validate


def crosstalk(
    probes_for: dict[str, str], targets: dict[str, str], at: Conditions = STANDARD
) -> dict[str, dict[str, float]]:
    """``{probe: {target: dG}}`` for full-length probes against each target.

    ``probes_for`` maps a name to the target sequence its probe is built from.
    A probe's own target is scored end to end; every other target gets its best
    available alignment, since it has no designed register.
    """
    return {
        p: {
            t: duplex_dg(
                reverse_complement(own), seq, register=(validate(seq) == validate(own)), at=at
            )
            for t, seq in targets.items()
        }
        for p, own in probes_for.items()
    }
