import json
import math

import pytest

import probemux as pm
from probemux.cli import main

MIR141 = pm.get("hsa-miR-141-3p").sequence
PROBE = pm.reverse_complement(MIR141)
FAMILY = {n: pm.get(n).sequence for n in pm.MIR200_FAMILY}
LAB = {"radius_m": 1.5e-3, "volume_m3": 50e-9, "seconds": 3600.0}
C = 1e-15


def dg_for(kd, at=pm.STANDARD):
    return at.rt * math.log(kd)


def integrate(n, s, kd, k, seconds, steps=20000):
    """RK4 on dB/dt = k[(n-B)(s-B) - kd B], independent of the closed form."""
    def rate(b):
        return k * ((n - b) * (s - b) - kd * b)
    b, h = 0.0, seconds / steps
    for _ in range(steps):
        k1 = rate(b)
        k2 = rate(b + h * k1 / 2)
        k3 = rate(b + h * k2 / 2)
        k4 = rate(b + h * k3)
        b += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return b / n


# --- conditions -------------------------------------------------------------

def test_default_conditions_are_viennarna_defaults():
    import RNA
    assert pm.STANDARD.temperature_c == RNA.md().temperature
    assert pm.STANDARD.salt_molar == pytest.approx(RNA.md().salt)
    assert pm.STANDARD.rt == pytest.approx(pm.RT)


@pytest.mark.parametrize("register", [True, False])
def test_heat_and_low_salt_weaken_the_duplex(register):
    base = pm.duplex_dg(PROBE, MIR141, register)
    assert pm.duplex_dg(PROBE, MIR141, register, pm.Conditions(60)) > base
    assert pm.duplex_dg(PROBE, MIR141, register, pm.Conditions(37, 0.15)) > base


def test_global_settings_are_restored():
    import RNA
    before = RNA.cvar.temperature, RNA.cvar.salt
    pm.duplex_dg(PROBE, MIR141, False, pm.Conditions(55, 0.1))
    assert (RNA.cvar.temperature, RNA.cvar.salt) == before
    assert pm.duplex_dg("GGGG", "CCCC", False) == pytest.approx(pm.duplex_dg("GGGG", "CCCC"), abs=0.01)


def test_net_energy_pays_for_folding():
    assert pm.folding_dg(MIR141) < -3.0  # miR-141-3p forms a hairpin on its own
    assert pm.folding_dg("AAAAAAAA") == pytest.approx(0.0, abs=1e-6)
    assert pm.net_dg(PROBE, MIR141) == pytest.approx(
        pm.duplex_dg(PROBE, MIR141) - pm.folding_dg(PROBE) - pm.folding_dg(MIR141))


def test_melting_point_is_where_kd_equals_probe_concentration():
    probe = pm.reverse_complement(MIR141[8:20])
    tm = pm.melting_c(probe, MIR141, 1e-9, register=False)
    at = pm.Conditions(tm)
    assert pm.kd_molar(pm.net_dg(probe, MIR141, False, at), at) == pytest.approx(1e-9, rel=0.05)
    assert pm.melting_c(probe, MIR141, 1e-7, False) > tm


def test_bad_conditions():
    for bad in ((-1, 1.0), (101, 1.0), (37, 0.0)):
        with pytest.raises(ValueError):
            pm.Conditions(*bad)


# --- finite-sample capture --------------------------------------------------

@pytest.mark.parametrize("c,kd", [
    (1e-15, 1e-10), (1e-9, 1e-9), (5e-9, 1e-10), (1e-8, 1e-12), (2.3e-9, 1e-8)])
def test_capture_matches_numerical_integration(c, kd):
    a = pm.Assay(**LAB, stirred=True)
    assert pm.captured_fraction(c, dg_for(kd), a) == pytest.approx(
        integrate(c, a.probe_molar, kd, a.kon, a.seconds), rel=1e-6)


def test_long_incubation_reaches_mass_action_equilibrium():
    a = pm.Assay(1.5e-3, 50e-9, 1e9, stirred=True)
    kd, s = 1e-9, a.probe_molar
    b = pm.captured_fraction(1e-9, dg_for(kd), a) * 1e-9
    assert (1e-9 - b) * (s - b) / b == pytest.approx(kd, rel=1e-6)


def test_never_exceeds_the_sample_or_the_sites():
    a = pm.Assay(1.5e-3, 50e-9, 1e9, stirred=True)
    for c in (1e-18, 1e-12, 1e-9, 1e-6):
        f = pm.captured_fraction(c, -40.0, a)
        assert 0 < f <= 1 + 1e-12
        assert f * c <= a.probe_molar * (1 + 1e-9)


def test_transport_limit_recovers_the_arrival_count():
    """Few molecules reached and very fast binding: capture is the arrival count."""
    a = pm.Assay(1.5e-3, 5e-6, 60.0, kon=1e9)
    held = pm.molar_to_number_density(C) * a.volume_m3
    assert a.damkohler > 1e3
    assert pm.captured_fraction(C, -40.0, a) * held == pytest.approx(
        pm.arrivals(C, a.radius_m, a.seconds), rel=2e-3)


def test_washing_removes_weak_binders_only():
    a, w = pm.Assay(**LAB, stirred=True), pm.Assay(**LAB, stirred=True, wash_seconds=600)
    weak, strong = dg_for(1e-9), dg_for(1e-15)
    assert pm.captured_fraction(C, weak, w) == pytest.approx(
        pm.captured_fraction(C, weak, a) * math.exp(-0.6), rel=1e-6)
    assert pm.captured_fraction(C, strong, w) == pytest.approx(
        pm.captured_fraction(C, strong, a), rel=1e-5)


def test_sites_vastly_outnumber_molecules_at_1_fm():
    a = pm.Assay(**LAB)
    assert a.sites / (pm.molar_to_number_density(C) * a.volume_m3) > 1e6


def test_zero_time_and_bad_input():
    assert pm.captured_fraction(C, -20.0, pm.Assay(1.5e-3, 50e-9, 0.0)) == 0.0
    with pytest.raises(ValueError):
        pm.captured_fraction(0.0, -20.0, pm.Assay(**LAB))
    for bad in ({"radius_m": 0}, {"volume_m3": -1}, {"seconds": -1}, {"wash_seconds": -1}, {"kon": 0}):
        with pytest.raises(ValueError):
            pm.Assay(**{**LAB, **bad})


@pytest.mark.parametrize("bad", [math.nan, math.inf, -1.0])
def test_new_inputs_reject_unusable_numbers(bad):
    good = {**LAB, "density_per_m2": 1e16, "kon": 1e6, "wash_seconds": 0.0, "diffusivity": 1e-10}
    for name in good:
        with pytest.raises(ValueError):
            pm.Assay(**{**good, name: bad})
    for call in (lambda: pm.captured_fraction(bad, -20.0, pm.Assay(**LAB)),
                 lambda: pm.Conditions(bad), lambda: pm.Conditions(37, bad),
                 lambda: pm.melting_c(PROBE, MIR141, bad),
                 lambda: pm.fit_penalty({1: 0.7, 2: bad})):
        with pytest.raises(ValueError):
            call()


# --- effective penalty ------------------------------------------------------

def test_fit_recovers_known_parameters():
    made = {n: pm.relative_signal(n, 5.0, 0.8) for n in (1, 2, 3, 4)}
    fit = pm.fit_penalty(made)
    assert fit.x == pytest.approx(5.0, rel=0.01)
    assert fit.penalty == pytest.approx(0.8, rel=0.01)
    assert fit.rmse < 1e-4


def test_published_signals_imply_a_far_smaller_penalty_than_rna():
    fit = pm.fit_penalty({1: 0.70, 2: 0.40, 3: 0.15})
    assert 0.5 < fit.penalty < 0.8
    assert fit.rmse < 0.02
    ddg = sorted(v.ddg for v in pm.scan(MIR141))
    assert ddg[len(ddg) // 2] > 5 * fit.penalty


def test_fit_rejects_unusable_data():
    for bad in ({1: 0.5}, {0: 0.9, 1: 0.5}, {1: 0.5, 2: 0.0}, {1: 1.2, 2: 0.5}):
        with pytest.raises(ValueError):
            pm.fit_penalty(bad)


# --- design -----------------------------------------------------------------

@pytest.fixture(scope="module")
def ranked():
    return pm.design(MIR141, FAMILY, pm.Assay(**LAB, stirred=True))


def test_design_tries_every_window_and_sorts(ranked):
    assert len(ranked) == sum(22 - k + 1 for k in range(8, 23))
    assert [c.margin for c in ranked] == sorted((c.margin for c in ranked), reverse=True)
    for c in ranked:
        assert c.probe == pm.reverse_complement(MIR141[c.start - 1:c.end])
        assert c.worst in FAMILY and c.worst != "hsa-miR-141-3p"


def test_shorter_probe_separates_what_full_length_cannot(ranked):
    full = next(c for c in ranked if len(c.probe) == 22)
    assert full.captured > 0.99 and full.margin < 1e-6
    assert len(ranked[0].probe) < 16 and ranked[0].margin > 0.3


def test_design_rejects_bad_input():
    a = pm.Assay(**LAB)
    with pytest.raises(ValueError):
        pm.design(MIR141, {"same": MIR141}, a)
    with pytest.raises(ValueError):
        pm.design(MIR141, FAMILY, a, min_length=30)


def test_unpairable_off_target_is_not_captured():
    a = pm.Assay(**LAB, stirred=True)
    best = pm.design("GGGGCCGGGGCC", {"none": "A" * 12}, a)[0]
    assert best.worst_captured == 0.0


def test_unpairable_strands_are_null_in_json(capsys):
    argv = ["capture", "GGGGCCGGGGCC", "--against", "AAAAAAAAAAAA", *LAB_ARGS]
    assert main(argv) == 0
    capsys.readouterr()
    assert main([*argv, "--json"]) == 0
    row = json.loads(capsys.readouterr().out)["targets"][1]
    assert row["kd_molar"] is None and row["captured_fraction"] == 0.0


# --- command line -----------------------------------------------------------

LAB_ARGS = ["--conc", "1000", "--radius", "1.5", "--minutes", "60", "--volume", "50"]


@pytest.mark.parametrize("argv", [
    ["scan", "hsa-miR-141-3p", "--temperature", "25"],
    ["scan", "UAACACUGUCUGG"],
    ["crosstalk", "hsa-miR-141-3p", "--against", "hsa-miR-200a-3p", "--salt", "0.15"],
    ["transport", *LAB_ARGS],
    ["capture", "hsa-miR-141-3p", "--against", "hsa-miR-200a-3p", *LAB_ARGS, "--wash", "5"],
    ["design", "hsa-miR-141-3p", "--against", "hsa-miR-200a-3p", *LAB_ARGS, "--stirred"],
    ["fit", "70", "40", "15"],
])
def test_every_command_prints_text_and_json(argv, capsys):
    assert main(argv) == 0
    assert capsys.readouterr().out.strip()
    assert main([*argv, "--json"]) == 0
    json.loads(capsys.readouterr().out)


def test_capture_uses_the_given_probe(capsys):
    argv = ["capture", "hsa-miR-141-3p", *LAB_ARGS, "--probe", "AUCUUUACCAGA", "--json"]
    assert main(argv) == 0
    out = json.loads(capsys.readouterr().out)
    assert out["probe"] == "AUCUUUACCAGA"
    assert out["targets"][0]["captured_fraction"] < 0.2  # still liquid


def test_sequences_and_mirbase_names_mix(tmp_path, capsys):
    fa = tmp_path / "mature.fa"
    fa.write_text(">mmu-x MIMAT2 Mus musculus x\nACGUACGU\n")
    argv = ["--mirbase", str(fa), "crosstalk", "UAACACUG", "mmu-x", "hsa-miR-21-5p", "--json"]
    assert main(argv) == 0
    assert list(json.loads(capsys.readouterr().out)) == ["UAACACUG", "mmu-x", "hsa-miR-21-5p"]


def test_cli_reports_errors(capsys):
    assert main(["fit", "120", "40"]) == 1
    assert main(["design", "hsa-miR-141-3p", "--against", "hsa-miR-141-3p", *LAB_ARGS]) == 1
    assert main(["scan", "hsa-miR-141-3p", "--temperature", "200"]) == 1
    assert capsys.readouterr().err.count("error:") == 3
