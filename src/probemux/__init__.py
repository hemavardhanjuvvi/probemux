"""ProbeMux: a small, uncalibrated model of microRNA probe hybridisation.

It does not reproduce published PNA sensor data. See README.md.
"""

from .mismatch import Variant, lowest_by_position, scan
from .panel import crosstalk
from .sequences import MIR200_FAMILY, SEED_SET, MiRNA, get, load_mirbase
from .surface import dilute_limit_ratio, occupancy, occupancy_ratio
from .thermo import PAIRS, RT, duplex_dg, kd_molar, reverse_complement, validate
from .transport import D_MIRNA_25C, arrivals, molar_to_number_density, steady_rate

__version__ = "0.1.0"

__all__ = [
    "D_MIRNA_25C",
    "MIR200_FAMILY",
    "PAIRS",
    "RT",
    "SEED_SET",
    "MiRNA",
    "Variant",
    "arrivals",
    "crosstalk",
    "dilute_limit_ratio",
    "duplex_dg",
    "get",
    "kd_molar",
    "load_mirbase",
    "lowest_by_position",
    "molar_to_number_density",
    "occupancy",
    "occupancy_ratio",
    "reverse_complement",
    "scan",
    "steady_rate",
    "validate",
]
