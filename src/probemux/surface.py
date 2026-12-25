"""Equilibrium occupancy of independent binding sites (Langmuir), at 37 C.

``theta = x / (1 + x)`` with ``x = c / Kd``. The ratio of occupancies for a
mismatched and a matched target tends to ``exp(-ddG/RT)`` when ``c`` is far below
both Kd values, and to 1 when it is far above them.

This holds the free concentration at ``c``, which needs far more target than probe
sites. At attomolar to femtomolar levels the opposite is true: see ``assay.py``.
"""

from __future__ import annotations

import math

from .thermo import RT, kd_molar


def occupancy(c_molar: float, dg_kcal: float) -> float:
    if not (math.isfinite(c_molar) and c_molar >= 0):
        raise ValueError("concentration must be a finite, non-negative number")
    x = c_molar / kd_molar(dg_kcal)
    return x / (1.0 + x)


def occupancy_ratio(ddg: float, c_molar: float, dg_perfect: float) -> float:
    """Occupancy by the mismatched target divided by that of the matched one."""
    if c_molar <= 0:
        raise ValueError("concentration must be positive")
    return occupancy(c_molar, dg_perfect + ddg) / occupancy(c_molar, dg_perfect)


def dilute_limit_ratio(ddg: float) -> float:
    """``exp(-ddG/RT)``: valid only when c is far below both Kd values."""
    return math.exp(-ddg / RT)
