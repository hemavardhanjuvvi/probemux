"""What penalty per mismatch would published relative signals imply?

Runs the occupancy model backwards. With ``x`` the available concentration over the
matched Kd, and the same penalty ``g`` for each mismatch::

    signal(n) = (1 + x) q / (1 + x q),   q = exp(-n g / RT)

``x`` and ``g`` are fitted. This describes data; it does not explain them, and with
three points and two parameters it is barely a test.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from .thermo import STANDARD, Conditions


@dataclass(frozen=True)
class EffectiveFit:
    x: float  # available concentration / matched Kd
    penalty: float  # kcal/mol per mismatch
    fitted: dict[int, float]  # relative signal, 0 to 1
    rmse: float


def relative_signal(n: int, x: float, penalty: float, at: Conditions = STANDARD) -> float:
    q = math.exp(-n * penalty / at.rt)
    return (1.0 + x) * q / (1.0 + x * q)


def fit_penalty(measured: dict[int, float], at: Conditions = STANDARD) -> EffectiveFit:
    """Least-squares fit to ``{mismatches: signal relative to the match, 0 to 1}``."""
    if len(measured) < 2 or min(measured) < 1:
        raise ValueError("need signals for at least two mismatch counts, each 1 or more")
    if not all(0.0 < y < 1.0 for y in measured.values()):
        raise ValueError("relative signals must lie between 0 and 1")

    def error(lx, g):
        return sum((relative_signal(n, 10**lx, g, at) - y) ** 2 for n, y in measured.items())

    # Coarse grid, then repeated refinement around the best point.
    lx, g, dx, dg = 0.0, 5.0, 4.0, 5.0
    for _ in range(40):
        grid = [(lx + dx * i / 10, max(0.0, g + dg * j / 10))
                for i in range(-10, 11) for j in range(-10, 11)]
        lx, g = min(grid, key=lambda p: error(*p))
        dx, dg = dx * 0.6, dg * 0.6
    fitted = {n: relative_signal(n, 10**lx, g, at) for n in measured}
    return EffectiveFit(10**lx, g, fitted, math.sqrt(error(lx, g) / len(measured)))
