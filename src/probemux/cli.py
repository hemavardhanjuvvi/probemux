"""Command line interface."""

from __future__ import annotations

import argparse
import json
import math
import sys

from .assay import Assay, captured_fraction
from .design import design
from .effective import fit_penalty
from .mismatch import lowest_by_position
from .panel import crosstalk
from .sequences import SEED_BY_NAME, get, load_mirbase
from .thermo import (
    BASES,
    PAIRS,
    Conditions,
    kd_molar,
    net_dg,
    reverse_complement,
    validate,
)
from .transport import arrivals, molar_to_number_density

AM = 1e-18  # mol/L


def _lookup(args, names):
    """Resolve each name; anything spelled only with ACGTU is taken as a sequence."""
    out = {n: validate(n) for n in names if n and set(n.upper()) <= set("ACGTU")}
    named = [n for n in names if n not in out]
    if not args.mirbase:
        out.update({n: get(n).sequence for n in named})
        return {n: out[n] for n in names}
    table = dict(SEED_BY_NAME)
    for species in sorted({n.split("-")[0] for n in named}):
        table.update(load_mirbase(args.mirbase, species))
    missing = [n for n in named if n not in table]
    if missing:
        raise KeyError(f"not found in {args.mirbase}: {', '.join(missing)}")
    out.update({n: table[n].sequence for n in named})
    return {n: out[n] for n in names}


def _conditions(args) -> Conditions:
    return Conditions(args.temperature, args.salt)


def _where(at: Conditions) -> str:
    return f"RNA-RNA at {at.temperature_c:g} C, {at.salt_molar:g} M salt"


def _assay(args) -> Assay:
    return Assay(
        radius_m=args.radius * 1e-3, volume_m3=args.volume * 1e-9, seconds=args.minutes * 60.0,
        density_per_m2=args.density * 1e4, kon=args.kon, wash_seconds=args.wash * 60.0,
        stirred=args.stirred,
    )


def _json(data) -> None:
    def clean(x):  # JSON has no infinity; "cannot pair" becomes null
        if isinstance(x, dict):
            return {k: clean(v) for k, v in x.items()}
        if isinstance(x, list):
            return [clean(v) for v in x]
        return None if isinstance(x, float) and not math.isfinite(x) else x

    print(json.dumps(clean(data), indent=2, allow_nan=False))


def cmd_scan(args) -> None:
    target = _lookup(args, [args.target])[args.target]
    probe = reverse_complement(target)
    at = _conditions(args)
    rows = []
    for i, (base, low) in enumerate(zip(target, lowest_by_position(target, at)), 1):
        pairing = [b for b in BASES if b != base and (probe[-i], b) in PAIRS]
        rows.append({"position": i, "base": base, "lowest_ddg": round(low, 2), "pairs": pairing})
    if args.json:
        return _json({"target": target, "probe": probe, "positions": rows})
    print(f"target {target}\nprobe  {probe}")
    print(f"{_where(at)}; not a prediction of sensor signal\n")
    print("pos base  lowest ddG (kcal/mol)  substitution that still pairs")
    for r in rows:
        print(f"{r['position']:3d}   {r['base']}  {r['lowest_ddg']:21.1f}  "
              f"{'/'.join(r['pairs']) or '-'}")


def cmd_crosstalk(args) -> None:
    own = _lookup(args, args.targets)
    at = _conditions(args)
    table = crosstalk(own, {**own, **_lookup(args, args.against)}, at)
    if args.json:
        return _json({p: {t: round(v, 2) for t, v in row.items()} for p, row in table.items()})
    print(f"duplex dG (kcal/mol), {_where(at)}; not a prediction of specificity\n")
    names = list(next(iter(table.values())))
    width = max(map(len, names)) + 2
    print(" " * width + "".join(f"{n:>{width}}" for n in names))
    for p, row in table.items():
        print(f"{p:<{width}}" + "".join(f"{row[n]:{width}.1f}" for n in names))


def cmd_transport(args) -> None:
    conc = args.conc * AM
    volume = args.volume * 1e-9 if args.volume is not None else None
    n = arrivals(conc, args.radius * 1e-3, args.minutes * 60.0, volume_m3=volume)
    held = molar_to_number_density(conc) * volume if volume is not None else None
    if args.json:
        return _json({"expected_arrivals": n, "molecules_in_sample": held})
    print(f"expected arrivals: {n:.3g} (still liquid, every arrival captured)")
    if held is not None:
        print(f"molecules in the sample: {held:.3g}")


def cmd_capture(args) -> None:
    own = _lookup(args, [args.target])[args.target]
    probe = validate(args.probe) if args.probe else reverse_complement(own)
    at, assay, conc = _conditions(args), _assay(args), args.conc * AM
    molecules = molar_to_number_density(conc) * assay.volume_m3
    rows = []
    for name, seq in {args.target: own, **_lookup(args, args.against)}.items():
        dg = net_dg(probe, seq, False, at)
        f = captured_fraction(conc, dg, assay, at)
        rows.append({"target": name, "net_dg": round(dg, 2), "kd_molar": kd_molar(dg, at),
                     "captured_fraction": f, "captured_molecules": f * molecules})
    if args.json:
        return _json({"probe": probe, "molecules_in_sample": molecules,
                      "probe_sites": assay.sites, "damkohler": assay.damkohler, "targets": rows})
    print(f"probe {probe}\n{_where(at)}; not a prediction of sensor signal")
    print(f"molecules in the sample: {molecules:.3g}    probe sites: {assay.sites:.3g}")
    if assay.damkohler > 1:
        print(f"transport-limited: binding is {assay.damkohler:.3g}x faster than arrival")
    width = max(len(r["target"]) for r in rows) + 2
    print(f"\n{'target':<{width}}{'net dG':>8}{'Kd (M)':>11}{'captured':>10}{'molecules':>11}")
    for r in rows:
        print(f"{r['target']:<{width}}{r['net_dg']:8.1f}{r['kd_molar']:11.1e}"
              f"{r['captured_fraction']:10.1%}{r['captured_molecules']:11.3g}")


def cmd_design(args) -> None:
    target = _lookup(args, [args.target])[args.target]
    if args.top < 1:
        raise ValueError("--top must be at least 1")
    at, assay = _conditions(args), _assay(args)
    found = design(target, _lookup(args, args.against), assay, args.conc * AM,
                   args.min_length, args.max_length, at)
    best = found[:args.top]
    if args.json:
        return _json([{**vars(c), "margin": c.margin} for c in best])
    print(f"target {target}\n{_where(at)}; a ranking under these assumptions, not a finished design")
    print(f"{len(found)} windows tried\n")
    size = max(max(len(c.probe) for c in best), 5) + 2
    print(f"{'window':<8}{'probe':<{size}}{'net dG':>7}{'Tm (C)':>8}{'captured':>10}"
          f"{'worst':>8}  off-target")
    for c in best:
        print(f"{f'{c.start}-{c.end}':<8}{c.probe:<{size}}{c.dg:7.1f}{c.melting_c:8.0f}"
              f"{c.captured:10.1%}{c.worst_captured:8.1%}  {c.worst}")


def cmd_fit(args) -> None:
    measured = {n: y / 100.0 for n, y in enumerate(args.percent, 1)}
    at = _conditions(args)
    fit = fit_penalty(measured, at)
    if args.json:
        return _json({"penalty_kcal": fit.penalty, "x": fit.x, "rmse": fit.rmse,
                      "fitted": fit.fitted})
    print(f"penalty per mismatch: {fit.penalty:.2f} kcal/mol")
    print(f"available concentration / matched Kd: {fit.x:.3g}\n")
    print("mismatches  measured  fitted")
    for n, y in measured.items():
        print(f"{n:10d}  {y:8.1%}  {fit.fitted[n]:6.1%}")
    print("\nTwo fitted parameters: this describes the data and does not explain them.")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="probemux", description="microRNA probe hybridisation model")
    p.add_argument("--mirbase", help="path to a miRBase mature.fa or mature.fa.gz file")
    sub = p.add_subparsers(dest="command", required=True)

    out = argparse.ArgumentParser(add_help=False)
    out.add_argument("--json", action="store_true", help="print JSON instead of a table")
    cond = argparse.ArgumentParser(add_help=False)
    cond.add_argument("--temperature", type=float, default=37.0, help="C (default 37)")
    cond.add_argument("--salt", type=float, default=1.021, help="NaCl, M (default 1.021)")
    lab = argparse.ArgumentParser(add_help=False)
    lab.add_argument("--conc", type=float, required=True, help="target concentration, aM")
    lab.add_argument("--radius", type=float, required=True, help="electrode radius, mm")
    lab.add_argument("--minutes", type=float, required=True, help="incubation, minutes")
    lab.add_argument("--volume", type=float, required=True, help="sample volume, uL")
    lab.add_argument("--wash", type=float, default=0.0, help="wash, minutes (default 0)")
    lab.add_argument("--stirred", action="store_true", help="remove the transport limit")
    lab.add_argument("--density", type=float, default=1e12,
                     help="probes per cm^2 (default 1e12, assumed)")
    lab.add_argument("--kon", type=float, default=1e6,
                     help="binding rate, 1/(M s) (default 1e6, assumed)")

    s = sub.add_parser("scan", parents=[cond, out], help="lowest mismatch penalty at each position")
    s.add_argument("target", help="miRNA name or sequence")
    s.set_defaults(func=cmd_scan)
    c = sub.add_parser("crosstalk", parents=[cond, out], help="probe-by-target energy table")
    c.add_argument("targets", nargs="+", help="miRNA names or sequences")
    c.add_argument("--against", nargs="*", default=[], help="extra targets")
    c.set_defaults(func=cmd_crosstalk)
    t = sub.add_parser("transport", parents=[out], help="expected diffusive arrivals at a disc")
    t.add_argument("--conc", type=float, required=True, help="concentration, aM")
    t.add_argument("--radius", type=float, required=True, help="electrode radius, mm")
    t.add_argument("--minutes", type=float, required=True, help="incubation, minutes")
    t.add_argument("--volume", type=float, help="sample volume, uL")
    t.set_defaults(func=cmd_transport)
    k = sub.add_parser("capture", parents=[lab, cond, out],
                       help="fraction of a finite sample captured, target by target")
    k.add_argument("target", help="miRNA name or sequence")
    k.add_argument("--probe", help="probe sequence, 5' to 3' (default: full-length)")
    k.add_argument("--against", nargs="*", default=[], help="extra targets")
    k.set_defaults(func=cmd_capture)
    d = sub.add_parser("design", parents=[lab, cond, out],
                       help="rank shorter probes by separation from off-targets")
    d.add_argument("target", help="miRNA name or sequence")
    d.add_argument("--against", nargs="+", required=True, help="off-targets")
    d.add_argument("--min-length", type=int, default=8)
    d.add_argument("--max-length", type=int)
    d.add_argument("--top", type=int, default=5, help="how many to print (default 5)")
    d.set_defaults(func=cmd_design)
    f = sub.add_parser("fit", parents=[cond, out],
                       help="penalty per mismatch implied by measured signals")
    f.add_argument("percent", nargs="+", type=float,
                   help="signal for 1, 2, 3... mismatches, %% of the match")
    f.set_defaults(func=cmd_fit)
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
