"""Free-energy penalty of substitutions in a target, for a fixed probe.

Penalties are RNA-RNA energies, not sensor signals.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations, product

from .thermo import BASES, STANDARD, Conditions, duplex_dg, reverse_complement, validate


@dataclass(frozen=True)
class Variant:
    positions: tuple[int, ...]  # 1-based, 5' to 3' in the target
    bases: tuple[str, ...]  # the new base at each position
    sequence: str
    ddg: float  # dG(variant) - dG(target), kcal/mol; positive is weaker


def scan(target: str, n: int = 1, at: Conditions = STANDARD) -> list[Variant]:
    """Every variant with ``n`` substitutions, scored against the full-length probe.

    There are ``C(L, n) * 3**n`` of them: 66, 2079 and 41580 for a 22-mer.
    """
    t = validate(target)
    if not 1 <= n <= len(t):
        raise ValueError("n must be between 1 and the target length")
    probe = reverse_complement(t)
    dg0 = duplex_dg(probe, t, at=at)
    out = []
    for where in combinations(range(len(t)), n):
        for new in product(*([b for b in BASES if b != t[i]] for i in where)):
            s = list(t)
            for i, b in zip(where, new):
                s[i] = b
            seq = "".join(s)
            ddg = duplex_dg(probe, seq, at=at) - dg0
            out.append(Variant(tuple(i + 1 for i in where), new, seq, ddg))
    return out


def lowest_by_position(target: str, at: Conditions = STANDARD) -> list[float]:
    """Smallest single-substitution penalty at each position."""
    lowest = [float("inf")] * len(validate(target))
    for v in scan(target, at=at):
        i = v.positions[0] - 1
        lowest[i] = min(lowest[i], v.ddg)
    return lowest
