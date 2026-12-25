"""Command line interface."""

from __future__ import annotations

import argparse
import sys

from .mismatch import lowest_by_position
from .panel import crosstalk
from .sequences import SEED_BY_NAME, get, load_mirbase
from .thermo import BASES, PAIRS, reverse_complement
from .transport import arrivals, molar_to_number_density


def _lookup(args, names):
    if not args.mirbase:
        return {n: get(n).sequence for n in names}
    table = dict(SEED_BY_NAME)
    for species in sorted({n.split("-")[0] for n in names}):
        table.update(load_mirbase(args.mirbase, species))
    missing = [n for n in names if n not in table]
    if missing:
        raise KeyError(f"not found in {args.mirbase}: {', '.join(missing)}")
    return {n: table[n].sequence for n in names}


def cmd_scan(args) -> None:
    target = _lookup(args, [args.target])[args.target]
    probe = reverse_complement(target)
    print(f"target {target}\nprobe  {probe}")
    print("RNA-RNA energies at 37 C; not a prediction of sensor signal\n")
    print("pos base  lowest ddG (kcal/mol)  substitution that still pairs")
    for i, (base, low) in enumerate(zip(target, lowest_by_position(target)), 1):
        pairing = [b for b in BASES if b != base and (probe[-i], b) in PAIRS]
        print(f"{i:3d}   {base}  {low:21.1f}  {'/'.join(pairing) or '-'}")


def cmd_crosstalk(args) -> None:
    own = _lookup(args, args.targets)
    table = crosstalk(own, {**own, **_lookup(args, args.against)})
    print("duplex dG (kcal/mol), RNA-RNA at 37 C; not a prediction of specificity\n")
    names = list(next(iter(table.values())))
    width = max(map(len, names)) + 2
    print(" " * width + "".join(f"{n:>{width}}" for n in names))
    for p, row in table.items():
        print(f"{p:<{width}}" + "".join(f"{row[n]:{width}.1f}" for n in names))


def cmd_transport(args) -> None:
    conc = args.conc * 1e-18
    volume = args.volume * 1e-9 if args.volume is not None else None
    n = arrivals(conc, args.radius * 1e-3, args.minutes * 60.0, volume_m3=volume)
    print(f"expected arrivals: {n:.3g} (still liquid, every arrival captured)")
    if volume is not None:
        print(f"molecules in the sample: {molar_to_number_density(conc) * volume:.3g}")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="probemux", description="microRNA probe hybridisation model")
    p.add_argument("--mirbase", help="path to a miRBase mature.fa or mature.fa.gz file")
    sub = p.add_subparsers(dest="command", required=True)
    s = sub.add_parser("scan", help="lowest mismatch penalty at each position")
    s.add_argument("target")
    s.set_defaults(func=cmd_scan)
    c = sub.add_parser("crosstalk", help="probe-by-target energy table")
    c.add_argument("targets", nargs="+")
    c.add_argument("--against", nargs="*", default=[], help="extra targets")
    c.set_defaults(func=cmd_crosstalk)
    t = sub.add_parser("transport", help="expected diffusive arrivals at a disc")
    t.add_argument("--conc", type=float, required=True, help="concentration, aM")
    t.add_argument("--radius", type=float, required=True, help="electrode radius, mm")
    t.add_argument("--minutes", type=float, required=True, help="incubation, minutes")
    t.add_argument("--volume", type=float, help="sample volume, uL")
    t.set_defaults(func=cmd_transport)
    return p


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    try:
        args.func(args)
    except (KeyError, ValueError, OSError) as e:
        # str() of a KeyError adds quotes around the message.
        print(f"error: {e.args[0] if isinstance(e, KeyError) else e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
