"""Expected diffusive arrivals at a disc electrode in still liquid.

Uses the Shoup-Szabo expression for the transient flux to an inlaid disc of
radius ``a`` (J. Electroanal. Chem. 140, 237, 1982)::

    J(t) = 4 D a c f(tau),  tau = 4 D t / a^2
    f = 0.7854 + 0.8862 tau^-1/2 + 0.2146 exp(-0.7823 tau^-1/2)

The steady-state result ``4 D a c`` holds only for ``t >> a^2 / D``, which is over
five hours for a 1.5 mm disc.

Assumes every arrival is captured, no stirring or evaporation-driven flow, and an
unbounded sample. ``volume_m3`` caps the answer at the molecules the sample holds;
it does not model depletion.
"""

from __future__ import annotations

import math

AVOGADRO = 6.02214076e23

#: Assumed diffusion coefficient of a ~22 nt RNA in water at 25 C, m^2/s.
D_MIRNA_25C = 1.2e-10


def molar_to_number_density(c_molar: float) -> float:
    """mol/L to molecules per cubic metre."""
    if not (math.isfinite(c_molar) and c_molar >= 0):
        raise ValueError("concentration must be a finite, non-negative number")
    return c_molar * AVOGADRO * 1000.0


def steady_rate(c_molar: float, radius_m: float, diffusivity: float = D_MIRNA_25C) -> float:
    """Long-time arrival rate ``4 D a c``, molecules per second."""
    if not (math.isfinite(radius_m) and radius_m > 0):
        raise ValueError("radius must be a finite, positive number")
    if not (math.isfinite(diffusivity) and diffusivity > 0):
        raise ValueError("diffusivity must be a finite, positive number")
    return 4.0 * diffusivity * radius_m * molar_to_number_density(c_molar)


def arrivals(
    c_molar: float,
    radius_m: float,
    seconds: float,
    diffusivity: float = D_MIRNA_25C,
    volume_m3: float | None = None,
) -> float:
    """Expected molecules reaching the disc in ``seconds``."""
    rate = steady_rate(c_molar, radius_m, diffusivity)
    if not (math.isfinite(seconds) and seconds >= 0):
        raise ValueError("time must be a finite, non-negative number")
    if volume_m3 is not None and not (math.isfinite(volume_m3) and volume_m3 >= 0):
        raise ValueError("volume must be a finite, non-negative number")
    # Integrate in u = sqrt(t), which removes the t^-1/2 singularity.
    if seconds == 0:
        return 0.0
    steps = 4000
    h = math.sqrt(seconds) / steps
    total = 0.0
    for i in range(steps):
        u = (i + 0.5) * h
        inv = radius_m / (2.0 * u * math.sqrt(diffusivity))  # tau^-1/2
        f = 0.7854 + 0.8862 * inv + 0.2146 * math.exp(-0.7823 * inv)
        total += f * 2.0 * u * h
    n = rate * total
    if volume_m3 is not None:
        n = min(n, molar_to_number_density(c_molar) * volume_m3)
    return n
