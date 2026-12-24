"""RNA-RNA duplex energies at 37 C, from ViennaRNA (Turner 2004 parameters).

Energies are in kcal/mol and negative when binding is favourable. Everything in
the package that turns an energy into a binding constant uses the same 37 C.

These are RNA-RNA numbers. ViennaRNA has no PNA-RNA parameters, and mismatch
penalties depend on the chemistry at the mismatch, so they should not be read as
penalties for a PNA probe.
"""

from __future__ import annotations

import math
from functools import lru_cache

import RNA

TEMPERATURE_K = 310.15
R_KCAL = 1.98720425864083e-3
RT = R_KCAL * TEMPERATURE_K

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
def _register_dg(p: str, t: str) -> float:
    return float(RNA.fold_compound(f"{p}&{t}").eval_structure(register_structure(p, t)))


@lru_cache(maxsize=65536)
def _best_dg(p: str, t: str) -> float:
    return float(RNA.duplexfold(p, t).energy)


def duplex_dg(probe: str, target: str, register: bool = True) -> float:
    """Duplex free energy, both strands written 5' to 3'.

    ``register=True`` scores the full-length, end-to-end duplex.
    ``register=False`` takes the best duplex ViennaRNA's ``duplexfold`` finds.
    """
    p, t = validate(probe), validate(target)
    return _register_dg(p, t) if register else _best_dg(p, t)


def kd_molar(dg_kcal: float) -> float:
    """Dissociation constant in mol/L at 37 C."""
    return math.exp(dg_kcal / RT)
