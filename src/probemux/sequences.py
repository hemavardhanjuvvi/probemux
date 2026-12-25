"""Mature miRNA sequences.

A small set is bundled, copied from miRBase with its accessions. For anything
else, download ``mature.fa`` from https://www.mirbase.org/download/mature.fa and
read it with :func:`load_mirbase`.
"""

from __future__ import annotations

import gzip
import os
from dataclasses import dataclass
from pathlib import Path

from .thermo import validate


@dataclass(frozen=True)
class MiRNA:
    name: str
    accession: str
    sequence: str

    def __post_init__(self):
        object.__setattr__(self, "sequence", validate(self.sequence))

    def __len__(self) -> int:
        return len(self.sequence)


#: Seed set: the miR-200 family (which includes miR-141) plus miR-21, miR-375
#: and miR-221. hsa-miR-200a-3p differs from hsa-miR-141-3p at two positions.
SEED_SET: tuple[MiRNA, ...] = (
    MiRNA("hsa-miR-141-3p", "MIMAT0000432", "UAACACUGUCUGGUAAAGAUGG"),
    MiRNA("hsa-miR-141-5p", "MIMAT0004598", "CAUCUUCCAGUACAGUGUUGGA"),
    MiRNA("hsa-miR-200a-3p", "MIMAT0000682", "UAACACUGUCUGGUAACGAUGU"),
    MiRNA("hsa-miR-200a-5p", "MIMAT0001620", "CAUCUUACCGGACAGUGCUGGA"),
    MiRNA("hsa-miR-200b-3p", "MIMAT0000318", "UAAUACUGCCUGGUAAUGAUGAC"),
    MiRNA("hsa-miR-200b-5p", "MIMAT0004571", "CAUCUUACUGGGCAGCAUUGGA"),
    MiRNA("hsa-miR-200c-3p", "MIMAT0000617", "UAAUACUGCCGGGUAAUGAUGGA"),
    MiRNA("hsa-miR-200c-5p", "MIMAT0004657", "CGUCUUACCCAGCAGUGUUUGG"),
    MiRNA("hsa-miR-429-3p", "MIMAT0001536", "UAAUACUGUCUGGUAAAACCGU"),
    MiRNA("hsa-miR-429-5p", "MIMAT0060796", "GUCUUACCAGACAUGGUUAGAC"),
    MiRNA("hsa-miR-21-5p", "MIMAT0000076", "UAGCUUAUCAGACUGAUGUUGACU"),
    MiRNA("hsa-miR-21-3p", "MIMAT0004494", "CAACACCAGUCGAUGGGCUGUCU"),
    MiRNA("hsa-miR-375-3p", "MIMAT0000728", "UUUGUUCGUUCGGCUCGCGUGA"),
    MiRNA("hsa-miR-375-5p", "MIMAT0037313", "GCGACGAGCCCCUCGCACAAACC"),
    MiRNA("hsa-miR-221-3p", "MIMAT0000278", "AGCUACAUUGUCUGCUGGGUUUC"),
    MiRNA("hsa-miR-221-5p", "MIMAT0004568", "ACCUGGCAUACAAUGUAGAUUU"),
)

SEED_BY_NAME = {m.name: m for m in SEED_SET}

#: The miR-200 family, 3p arms.
MIR200_FAMILY = (
    "hsa-miR-141-3p",
    "hsa-miR-200a-3p",
    "hsa-miR-200b-3p",
    "hsa-miR-200c-3p",
    "hsa-miR-429-3p",
)


def get(name: str) -> MiRNA:
    """Look a seed-set miRNA up by name."""
    try:
        return SEED_BY_NAME[name]
    except KeyError:
        raise KeyError(
            f"{name!r} is not in the bundled seed set. "
            "Load the full miRBase release with load_mirbase()."
        ) from None


def load_mirbase(path: str | os.PathLike, species: str | None = "hsa") -> dict[str, MiRNA]:
    """Parse a miRBase ``mature.fa`` file, plain or gzipped (``.gz``).

    Header lines look like::

        >hsa-let-7a-5p MIMAT0000062 Homo sapiens let-7a-5p

    `species` filters on the name prefix; pass None to keep every organism.
    """
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(
            f"{p} not found. Download it with:\n"
            "  curl -O https://www.mirbase.org/download/mature.fa"
        )
    if p.is_dir():
        raise ValueError(f"{p} is a folder, not a FASTA file")

    out: dict[str, MiRNA] = {}
    name = accession = None
    chunks: list[str] = []

    def flush():
        if name and chunks:
            seq = "".join(chunks)
            if species is None or name.startswith(species + "-"):
                out[name] = MiRNA(name, accession or "", seq)

    opener = gzip.open if p.suffix == ".gz" else open
    with opener(p, "rt", encoding="utf-8") as fh:
        for number, line in enumerate(fh, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                parts = line[1:].split()
                if not parts:
                    raise ValueError(f"{p}, line {number}: header has no name")
                name = parts[0]
                accession = parts[1] if len(parts) > 1 else ""
                chunks = []
            else:
                chunks.append(line)
    flush()
    return out
