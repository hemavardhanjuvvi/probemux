import gzip
import math

import pytest

import probemux as pm
from probemux.cli import main

MIR141 = "UAACACUGUCUGGUAAAGAUGG"
PROBE = pm.reverse_complement(MIR141)

# Turner 2004 Watson-Crick stacks at 37 C, 5'->3' on one strand, as rounded in ViennaRNA.
STACK = {"AA": -0.9, "UU": -0.9, "AU": -1.1, "UA": -1.3, "CU": -2.1, "AG": -2.1,
         "CA": -2.1, "UG": -2.1, "GU": -2.2, "AC": -2.2, "GA": -2.4, "UC": -2.4,
         "CG": -2.4, "GG": -3.3, "CC": -3.3, "GC": -3.4}


def by_hand(seq):
    ends = sum(0.5 for b in (seq[0], seq[-1]) if b in "AU")
    return 4.1 + ends + sum(STACK[seq[i:i + 2]] for i in range(len(seq) - 1))


@pytest.mark.parametrize("m", pm.SEED_SET, ids=lambda m: m.name)
def test_perfect_duplex_matches_a_hand_sum(m):
    assert pm.duplex_dg(pm.reverse_complement(m.sequence), m.sequence) == pytest.approx(
        by_hand(m.sequence), abs=0.05)


def test_sequences_are_validated():
    assert pm.reverse_complement("ACGT") == "ACGU"
    for bad in ("", "ACGX"):
        with pytest.raises(ValueError):
            pm.validate(bad)
    with pytest.raises(ValueError):
        pm.duplex_dg("ACGU", "ACGUA")


def test_energy_and_kd_share_one_temperature():
    import RNA
    assert RNA.md().temperature == pytest.approx(37.0)
    assert pm.RT == pytest.approx(0.61633, abs=1e-4)
    assert pm.kd_molar(-pm.RT * math.log(1e9)) == pytest.approx(1e-9)


@pytest.mark.parametrize("n,count", [(1, 66), (2, 2079)])
def test_scan_counts(n, count):
    variants = pm.scan(MIR141, n)
    assert len({v.sequence for v in variants}) == len(variants) == count
    assert all(sum(a != b for a, b in zip(v.sequence, MIR141)) == n for v in variants)


def test_internal_non_pairing_changes_cost_energy():
    for v in pm.scan(MIR141):
        i = v.positions[0]
        if 2 < i < 21 and (PROBE[-i], v.bases[0]) not in pm.PAIRS:
            assert v.ddg > 1.0


def test_lowest_by_position():
    low = pm.lowest_by_position(MIR141)
    assert len(low) == 22
    assert low[15] == pytest.approx(-0.1, abs=0.05)  # A16G leaves a wobble pair
    assert max(low) == pytest.approx(6.7, abs=0.05)


def test_occupancy_limits():
    dg = -15.0
    kd = pm.kd_molar(dg)
    assert pm.occupancy(kd, dg) == pytest.approx(0.5)
    assert pm.occupancy_ratio(3.0, kd * 1e-6, dg) == pytest.approx(pm.dilute_limit_ratio(3.0), rel=1e-3)
    assert pm.occupancy_ratio(3.0, kd * 1e6, dg) == pytest.approx(1.0, abs=1e-3)


def test_matched_mir141_duplex_is_saturated_at_attomolar():
    assert 1e-18 / pm.kd_molar(pm.duplex_dg(PROBE, MIR141)) > 1e6


def test_arrivals_limits():
    c, d = 1e-18, pm.D_MIRNA_25C
    a, t = 5e-3, 1.0
    planar = 2 * math.pi * a**2 * pm.molar_to_number_density(c) * math.sqrt(d * t / math.pi)
    assert pm.arrivals(c, a, t) == pytest.approx(planar, rel=0.02)
    a, t = 10e-6, 3.6e5
    assert pm.arrivals(c, a, t) == pytest.approx(pm.steady_rate(c, a) * t, rel=0.01)


def test_arrivals_matches_closed_form_at_long_times():
    """Known expansion: f = 1 + 0.71835 tau^-1/2 + ..., integrated over time."""
    c, a, t, d = 1e-18, 1e-4, 3.6e4, pm.D_MIRNA_25C
    expected = pm.steady_rate(c, a) * (t + 0.71835 * a / math.sqrt(d) * math.sqrt(t))
    assert pm.arrivals(c, a, t) == pytest.approx(expected, rel=2e-3)


def test_arrivals_edges():
    assert pm.arrivals(1e-18, 1e-3, 0.0) == 0.0
    held = pm.molar_to_number_density(1e-18) * 1e-9
    assert pm.arrivals(1e-18, 1.5e-3, 3.6e5, volume_m3=1e-9) == pytest.approx(held)
    for args in ((-1.0, 1e-3, 1.0), (1e-18, 0.0, 1.0), (1e-18, 1e-3, -1.0)):
        with pytest.raises(ValueError):
            pm.arrivals(*args)


def test_crosstalk_own_target_is_strongest():
    fam = {n: pm.get(n).sequence for n in pm.MIR200_FAMILY}
    table = pm.crosstalk(fam, fam)
    for name, row in table.items():
        assert min(row, key=row.get) == name
        assert all(v < 0 for v in row.values())
    row = table["hsa-miR-141-3p"]
    assert row["hsa-miR-200a-3p"] - row["hsa-miR-141-3p"] == pytest.approx(6.5, abs=0.05)


def test_mir200a_differs_at_two_positions():
    b = pm.get("hsa-miR-200a-3p").sequence
    assert [i for i, (x, y) in enumerate(zip(MIR141, b), 1) if x != y] == [17, 22]


def test_load_mirbase(tmp_path):
    fa = tmp_path / "mature.fa"
    fa.write_text(">hsa-x MIMAT1 Homo sapiens x\nUAAC\nACUG\n>mmu-x MIMAT2 Mus musculus x\nACGU\n")
    assert {k: v.sequence for k, v in pm.load_mirbase(fa).items()} == {"hsa-x": "UAACACUG"}
    assert len(pm.load_mirbase(fa, species=None)) == 2


def test_cli(capsys):
    assert main(["scan", "hsa-miR-141-3p"]) == 0
    assert main(["crosstalk", "hsa-miR-141-3p", "--against", "hsa-miR-200a-3p"]) == 0
    assert main(["transport", "--conc", "10", "--radius", "1.5", "--minutes", "60", "--volume", "50"]) == 0
    assert main(["scan", "nope"]) == 1
    assert "not in the bundled" in capsys.readouterr().err


@pytest.mark.parametrize("bad", [math.nan, math.inf, -1.0])
def test_transport_and_occupancy_reject_unusable_numbers(bad):
    good = {"c_molar": 1e-18, "radius_m": 1e-3, "seconds": 60.0, "diffusivity": 1e-10, "volume_m3": 1e-9}
    pm.arrivals(**good)
    for name in good:
        with pytest.raises(ValueError):
            pm.arrivals(**{**good, name: bad})
    with pytest.raises(ValueError):
        pm.occupancy(bad, -15.0)
    with pytest.raises(ValueError):
        pm.arrivals(1e-18, 1e-3, 60.0, diffusivity=0.0)


def test_cli_rejects_a_negative_volume(capsys):
    assert main(["transport", "--conc", "10", "--radius", "1.5", "--minutes", "60", "--volume", "-50"]) == 1
    out = capsys.readouterr()
    assert out.out == "" and "volume" in out.err


def test_crosstalk_spots_the_own_target_in_any_spelling():
    own = pm.get("hsa-miR-375-3p").sequence  # its best alignment scores below its end-to-end duplex
    for same in (own.lower(), own.replace("U", "T")):
        assert pm.crosstalk({"p": own}, {"t": same})["p"]["t"] == pytest.approx(
            pm.duplex_dg(pm.reverse_complement(own), own), abs=1e-3)


FASTA = ">hsa-x MIMAT1 Homo sapiens x\nUAACACUG\n>mmu-x MIMAT2 Mus musculus x\nACGUACGU\n"


def test_cli_reads_any_species_plain_or_gzipped(tmp_path, capsys):
    fa, gz = tmp_path / "mature.fa", tmp_path / "mature.fa.gz"
    fa.write_text(FASTA)
    gz.write_bytes(gzip.compress(FASTA.encode()))
    for path in (fa, gz):
        assert main(["--mirbase", str(path), "scan", "mmu-x"]) == 0
        assert "target ACGUACGU" in capsys.readouterr().out
        assert main(["--mirbase", str(path), "crosstalk", "hsa-x", "--against", "mmu-x"]) == 0
        capsys.readouterr()
    assert main(["--mirbase", str(fa), "scan", "mmu-y"]) == 1
    assert "not found in" in capsys.readouterr().err


def test_cli_explains_an_unusable_mirbase_file(tmp_path, capsys):
    nameless, binary = tmp_path / "nameless.fa", tmp_path / "binary.fa"
    nameless.write_text(">\nACGU\n")
    binary.write_bytes(gzip.compress(FASTA.encode()))
    for path, words in ((tmp_path, "is a folder"), (nameless, "line 1"), (binary, "decode"),
                        (tmp_path / "missing.fa", "not found")):
        assert main(["--mirbase", str(path), "scan", "hsa-x"]) == 1
        assert words in capsys.readouterr().err
