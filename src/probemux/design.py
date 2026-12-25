"""Rank shorter probes by how well they separate a target from its relatives.

A full-length probe binds so tightly that close relatives are captured too. Every
window of the target is tried as a probe, and scored by the fraction of target
captured minus the fraction of the worst off-target captured at the same
concentration. RNA-RNA energies: a ranking to think with, not a finished design.
"""

from __future__ import annotations

from dataclasses import dataclass

from .assay import Assay, captured_fraction
from .thermo import (
    STANDARD,
    Conditions,
    kd_molar,
    melting_c,
    net_dg,
    reverse_complement,
    validate,
)


@dataclass(frozen=True)
class Candidate:
    start: int  # 1-based, in the target
    end: int  # inclusive
    probe: str  # 5' to 3'
    dg: float  # net of unfolding both strands, kcal/mol
    kd: float  # mol/L
    melting_c: float  # at the assay's probe concentration
    captured: float  # fraction of target molecules
    worst: str  # name of the most-captured off-target
    worst_captured: float

    @property
    def margin(self) -> float:
        return self.captured - self.worst_captured


def design(
    target: str,
    against: dict[str, str],
    assay: Assay,
    c_molar: float = 1e-15,
    min_length: int = 8,
    max_length: int | None = None,
    at: Conditions = STANDARD,
) -> list[Candidate]:
    """Every probe window, best margin first."""
    t = validate(target)
    others = {n: validate(s) for n, s in against.items() if validate(s) != t}
    if not others:
        raise ValueError("give at least one off-target that differs from the target")
    longest = len(t) if max_length is None else min(max_length, len(t))
    if not 4 <= min_length <= longest:
        raise ValueError("lengths must satisfy 4 <= min_length <= max_length <= target length")

    out = []
    for size in range(min_length, longest + 1):
        for i in range(len(t) - size + 1):
            probe = reverse_complement(t[i:i + size])

            def capture(seq, probe=probe):
                return captured_fraction(c_molar, net_dg(probe, seq, False, at), assay, at)

            dg = net_dg(probe, t, False, at)
            caught = {n: capture(s) for n, s in others.items()}
            worst = max(caught, key=caught.get)
            out.append(Candidate(
                i + 1, i + size, probe, dg, kd_molar(dg, at),
                melting_c(probe, t, assay.probe_molar, False, at.salt_molar),
                capture(t), worst, caught[worst],
            ))
    return sorted(out, key=lambda c: (-c.margin, len(c.probe), c.start))
