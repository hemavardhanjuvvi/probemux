"""Capture from a finite sample: depletion, transport, binding rate and washing.

``surface.py`` holds the free concentration fixed. A small, dilute sample cannot do
that: 50 uL at 1 fM holds about 30,000 molecules, and a millimetre-sized electrode
has billions of probe sites. Here ``N`` molecules meet ``S`` sites::

    dB/dt = (k / V) [(N - B)(S - B) - K B],   K = Kd V

which has a closed-form solution. Transport enters through the usual
quasi-steady two-compartment rate, ``k = kon / (1 + kon S / km)``, where ``km`` is the
liquid volume the disc collects per second averaged over the incubation. Binding
and release slow down together, so the equilibrium does not move.

Not modelled: steric and charge effects at the surface, non-specific binding,
competition between targets, and the electrochemical readout. ``kon`` and
the probe density are inputs, and the defaults are assumptions, not measurements.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from .thermo import STANDARD, Conditions, kd_molar
from .transport import AVOGADRO, D_MIRNA_25C, arrivals, molar_to_number_density


@dataclass(frozen=True)
class Assay:
    radius_m: float
    volume_m3: float
    seconds: float
    density_per_m2: float = 1e16  # 1e12 per cm^2, assumed
    kon: float = 1e6  # 1/(M s), assumed and the same for every target
    wash_seconds: float = 0.0
    stirred: bool = False  # True removes the transport limit
    diffusivity: float = D_MIRNA_25C

    def __post_init__(self):
        for name in ("radius_m", "volume_m3", "density_per_m2", "kon", "diffusivity"):
            value = getattr(self, name)
            if not (math.isfinite(value) and value > 0):
                raise ValueError(f"{name} must be a finite, positive number")
        for value in (self.seconds, self.wash_seconds):
            if not (math.isfinite(value) and value >= 0):
                raise ValueError("time must be a finite, non-negative number")

    @property
    def sites(self) -> float:
        return self.density_per_m2 * math.pi * self.radius_m**2

    @property
    def probe_molar(self) -> float:
        """Concentration the probes would have if spread through the sample."""
        return self.sites / molar_to_number_density(1.0) / self.volume_m3

    @property
    def damkohler(self) -> float:
        """Binding rate over transport rate; far above 1 means transport-limited."""
        if self.stirred or self.seconds == 0:
            return 0.0
        density = molar_to_number_density(1e-15)
        reached = arrivals(1e-15, self.radius_m, self.seconds, self.diffusivity)
        km = reached / density / self.seconds  # m^3/s
        return self.kon / (1000.0 * AVOGADRO) * self.sites / km


def captured_fraction(
    c_molar: float, dg_kcal: float, assay: Assay, at: Conditions = STANDARD
) -> float:
    """Fraction of the sample's target molecules on the surface at read-out."""
    if not (math.isfinite(c_molar) and c_molar > 0):
        raise ValueError("concentration must be a finite, positive number")
    kd = kd_molar(dg_kcal, at)
    if kd == math.inf:
        return 0.0
    # Work in mol/L of sample volume; only the products matter.
    n, s = c_molar, assay.probe_molar
    b = n + s + kd
    # (n + s + kd)^2 - 4 n s, written so that it cannot lose precision
    gap = math.sqrt((n - s) ** 2 + kd * (2.0 * (n + s) + kd))
    low = 2.0 * n * s / (b + gap)  # equilibrium amount bound
    high = 0.5 * (b + gap)
    k = assay.kon / (1.0 + assay.damkohler)
    decay = math.exp(-k * gap * assay.seconds)
    rise = -math.expm1(-k * gap * assay.seconds)
    bound = low * high * rise / (high - low * decay) if rise else 0.0
    # Washing: fresh buffer, no rebinding, so the intrinsic off-rate applies.
    return bound / n * math.exp(-assay.kon * kd * assay.wash_seconds)
