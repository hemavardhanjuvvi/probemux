"""RNA-RNA duplex energies from ViennaRNA (Turner 2004 parameters).

Energies are in kcal/mol and negative when binding is favourable. The default is
37 C and 1.021 M NaCl, where the parameters were measured. Pass a
:class:`Conditions` to change either; use the same one for an energy and for the
binding constant made from it.

These are RNA-RNA numbers. ViennaRNA has no PNA-RNA parameters, and mismatch
penalties depend on the chemistry at the mismatch, so they should not be read as
penalties for a PNA probe.
"""

from __future__ import annotations

import math
from contextlib import contextmanager
from dataclasses import dataclass
from functools import lru_cache

import RNA

TEMPERATURE_K = 310.15
R_KCAL = 1.98720425864083e-3
RT = R_KCAL * TEMPERATURE_K


@dataclass(frozen=True)
class Conditions:
    """Temperature and monovalent salt. Salt uses ViennaRNA's own correction."""

    temperature_c: float = 37.0
    salt_molar: float = 1.021

    def __post_init__(self):
        if not 0.0 <= self.temperature_c <= 100.0:
            raise ValueError("temperature must be between 0 and 100 C")
        if not (math.isfinite(self.salt_molar) and self.salt_molar > 0):
            raise ValueError("salt concentration must be a finite, positive number")

    @property
    def rt(self) -> float:
        return R_KCAL * (self.temperature_c + 273.15)


STANDARD = Conditions()


def _model(at: Conditions):
    md = RNA.md()
    md.temperature = at.temperature_c
    md.salt = at.salt_molar
    return md


@contextmanager
def _global_model(at: Conditions):
    """``duplexfold`` only reads ViennaRNA's global settings. Not thread-safe."""
    old = RNA.cvar.temperature, RNA.cvar.salt
    RNA.cvar.temperature, RNA.cvar.salt = at.temperature_c, at.salt_molar
    try:
        yield
    finally:
        RNA.cvar.temperature, RNA.cvar.salt = old

BASES = "ACGU"
_COMPLEMENT = {"A": "U", "U": "A", "G": "C", "C": "G"}

#: Pairs the RNA energy model recognises, including the G.U wobble.
PAIRS = frozenset({("A", "U"), ("U", "A"), ("G", "C"), ("C", "G"), ("G", "U"), ("U", "G")})


def validate(seq: str) -> str:
    """Return ``seq`` in the RNA alphabet; raise if it is empty or not A/C/G/T/U."""
    s = seq.strip().upper().replace("T", "U")
    if not s:
        raise ValueError("empty sequence")
    bad = sorted(set(s) - set(BASES))
    if bad:
        raise ValueError(f"sequence contains other characters than ACGU: {bad}")
    return s


def reverse_complement(seq: str) -> str:
    return "".join(_COMPLEMENT[b] for b in reversed(validate(seq)))


def register_structure(probe: str, target: str) -> str:
    """Dot-bracket string pairing the strands end to end.

    Probe base k faces target base L-k+1. Positions that cannot pair are left
    open. The two strands are concatenated without a separator, which is how
    ViennaRNA expects a dimer structure.
    """
    p, t = validate(probe), validate(target)
    if len(p) != len(t):
        raise ValueError("the end-to-end register needs strands of equal length")
    paired = [(a, b) in PAIRS for a, b in zip(p, reversed(t))]
    return "".join("(" if x else "." for x in paired) + "".join(
        ")" if x else "." for x in reversed(paired)
    )


@lru_cache(maxsize=65536)
def _register_dg(p: str, t: str, at: Conditions) -> float:
    return float(RNA.fold_compound(f"{p}&{t}", _model(at)).eval_structure(register_structure(p, t)))


@lru_cache(maxsize=65536)
def _best_dg(p: str, t: str, at: Conditions) -> float:
    with _global_model(at):
        energy = float(RNA.duplexfold(p, t).energy)
    return energy if energy < 1e4 else math.inf  # ViennaRNA returns 1e5 for "no pairs"


@lru_cache(maxsize=65536)
def _folding_dg(s: str, at: Conditions) -> float:
    return float(RNA.fold_compound(s, _model(at)).pf()[1])


def duplex_dg(
    probe: str, target: str, register: bool = True, at: Conditions = STANDARD
) -> float:
    """Duplex free energy, both strands written 5' to 3'.

    ``register=True`` scores the full-length, end-to-end duplex.
    ``register=False`` takes the best duplex ViennaRNA's ``duplexfold`` finds, or
    infinity if the strands cannot pair at all.
    """
    p, t = validate(probe), validate(target)
    return _register_dg(p, t, at) if register else _best_dg(p, t, at)


def folding_dg(seq: str, at: Conditions = STANDARD) -> float:
    """Free energy of a single strand folding on itself; zero or negative."""
    return _folding_dg(validate(seq), at)


def net_dg(probe: str, target: str, register: bool = True, at: Conditions = STANDARD) -> float:
    """Duplex energy after paying to unfold both free strands."""
    return duplex_dg(probe, target, register, at) - folding_dg(probe, at) - folding_dg(target, at)


def kd_molar(dg_kcal: float, at: Conditions = STANDARD) -> float:
    """Dissociation constant in mol/L."""
    return math.exp(dg_kcal / at.rt) if dg_kcal < math.inf else math.inf


def melting_c(
    probe: str, target: str, probe_molar: float, register: bool = True, salt_molar: float = 1.021
) -> float:
    """Temperature (C) at which half the target is bound, with the probe in excess.

    Found by bisection on ``Kd(T) = probe_molar``. Clamped to 0 and 100 C.
    """
    if not (math.isfinite(probe_molar) and probe_molar > 0):
        raise ValueError("probe concentration must be a finite, positive number")

    def bound(temp):
        at = Conditions(temp, salt_molar)
        return kd_molar(net_dg(probe, target, register, at), at) < probe_molar

    lo, hi = 0.0, 100.0
    if not bound(lo):
        return lo
    if bound(hi):
        return hi
    while hi - lo > 0.01:
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if bound(mid) else (lo, mid)
    return 0.5 * (lo + hi)
