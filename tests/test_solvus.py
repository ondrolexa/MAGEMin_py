"""Tests for solvus disambiguation (magemin._solvus / compute(..., name_solvus=True))."""

from magemin import MAGEMin, base_phase_name, bulk_rocks, solvus_name

_WT_BULK = [50.0, 15.0, 10.0, 8.0, 9.0, 0.5, 3.0, 1.5, 0.0, 0.0, 2.0]


def test_name_solvus_false_leaves_names_unchanged(ig: MAGEMin) -> None:
    """With name_solvus=False, solution-phase names are the raw model names."""
    result = ig.compute(P=8, T=800, bulk=bulk_rocks.KLB1_IG, name_solvus=False)
    assert "spl" in result.ph


def test_name_solvus_true_disambiguates_fsp(ig: MAGEMin) -> None:
    """name_solvus=True (the default) renames fsp to its disambiguated mineral name (pl here)."""
    plain = ig.compute(P=10, T=1100, bulk=_WT_BULK, sys_in="wt", name_solvus=False)
    disambiguated = ig.compute(P=10, T=1100, bulk=_WT_BULK, sys_in="wt", name_solvus=True)

    # Phase order is a levelling artifact; only the names are under test.
    assert sorted(plain.ph) == ["cpx", "fsp", "liq"]
    assert disambiguated.ph == tuple("pl" if p == "fsp" else p for p in plain.ph)
    # Only the ph_type[i] == 1 (solution phase) entries can move; pure-phase
    # entries (none here) and everything else about the result is untouched.
    assert disambiguated.g == plain.g
    assert disambiguated.ph_frac == plain.ph_frac


def test_name_solvus_independent_of_light(ig: MAGEMin) -> None:
    """name_solvus works even when light=True skips building solution_phases."""
    result = ig.compute(P=10, T=1100, bulk=_WT_BULK, sys_in="wt", light=True, name_solvus=True)

    assert result.solution_phases == ()
    assert sorted(result.ph) == ["cpx", "liq", "pl"]


def test_base_phase_name_round_trips_solvus_name() -> None:
    """base_phase_name inverts solvus_name for the default mb_cpx=0 case."""
    assert base_phase_name("ig", "pl") == "fsp"
    assert base_phase_name("ig", "afs") == "fsp"
    assert base_phase_name("ig", "mgt") == "spl"


def test_solvus_name_synthetic_fsp_threshold() -> None:
    """solvus_name disambiguates fsp using comp_variables[1] against the 0.5 threshold."""
    assert solvus_name("ig", "fsp", [0.0, 0.9]) == "afs"
    assert solvus_name("ig", "fsp", [0.0, 0.1]) == "pl"


def test_solvus_name_cpx_pigeonite_threshold() -> None:
    """Pigeonite needs comp_variables[2] > 0.85 (raised from 0.6 in MAGEMin 2.1.0)."""
    for database, model in (("ig", "cpx"), ("igad", "cpx"), ("all", "cpx_W24"), ("all", "cpx_T21")):
        assert solvus_name(database, model, [0.0, 0.0, 0.7, 0.0]) == "cpx"
        assert solvus_name(database, model, [0.0, 0.0, 0.9, 0.0]) == "pig"
        assert solvus_name(database, model, [0.0, 0.0, 0.7, 0.6]) == "Na-cpx"
    assert base_phase_name("all", "pig") == "cpx_W24"


def test_all_database_h26_models(require_library: None) -> None:
    """MAGEMin 2.1.0 added the H26 liquid/biotite/amphibole/fluid models to "all"."""
    names = MAGEMin("all").solution_phase_names
    for model in ("liq_H26", "bi_H26", "amp_H26", "fl_H26", "cpx_T21"):
        assert model in names


def test_solvus_name_all_database_ilmm_models() -> None:
    """Both Mn-free (ilmm_W14) and Mn-bearing (ilmmn_W14) models split."""
    for model in ("ilmm_W14", "ilmmn_W14"):
        assert solvus_name("all", model, [0.8, 0.0, 0.0, 0.0]) == "ilmm"
        assert solvus_name("all", model, [0.2, 0.0, 0.0, 0.0]) == "hemm"
    assert base_phase_name("all", "ilmm") == "ilmm_W14"


def test_solvus_name_all_database_oamp_model(require_library: None) -> None:
    """The "all" database's orthoamphibole model (`oamp_D12` since MAGEMin 2.0.9)."""
    assert "oamp_D12" in MAGEMin("all").solution_phase_names
    assert solvus_name("all", "oamp_D12", [0.0, 0.1]) == "anth"
    assert solvus_name("all", "oamp_D12", [0.0, 0.5]) == "ged"
    assert base_phase_name("all", "ged") == "oamp_D12"


def test_solvus_name_unrecognized_database_returns_unchanged() -> None:
    """A database with no disambiguation rules returns the name unchanged."""
    assert solvus_name("mtl", "spl", [0.9]) == "spl"
    assert solvus_name("sb11", "spl", [0.9]) == "spl"


def test_solvus_suppress_phases_interop(ig: MAGEMin) -> None:
    """base_phase_name converts a disambiguated name back for use in suppress_phases."""
    disambiguated = ig.compute(P=10, T=1100, bulk=_WT_BULK, sys_in="wt", name_solvus=True)
    assert "pl" in disambiguated.ph

    raw_name = base_phase_name(disambiguated.database, "pl")
    assert raw_name == "fsp"

    suppressed = ig.compute(P=10, T=1100, bulk=_WT_BULK, sys_in="wt", suppress_phases=[raw_name])
    assert "fsp" not in suppressed.ph
    assert suppressed.status == 0
