"""Tests for the model-variant switch and single solution-phase evaluation.

MAGEMin_api.h's MAGEMin_SetModelVariant, MAGEMin_SolutionPhaseSize/EndmemberNames/VariableNames,
MAGEMin_EvaluateSolutionPhase and MAGEMin_MinimizeSolutionPhase (MAGEMin 2.1.1). Reference values
follow upstream's examples/solution_phase_driving_force.c (FPWorldMedian pelite, "mp").
"""

from collections.abc import Iterator

import pytest

from magemin import MAGEMin, Point, multi_point_minimization
from magemin.errors import MAGEMinComputeError, MAGEMinInitError

# FPWorldMedian pelite (mol), Forshaw & Pattison (2023): SiO2 Al2O3 CaO MgO FeO K2O Na2O TiO2 O
# MnO H2O.
_FPWM = [70.999, 12.8065, 0.771, 3.978, 6.342, 2.7895, 1.481, 0.758, 0.72933, 0.075, 30.0]


@pytest.fixture
def mp(require_library: None) -> Iterator[MAGEMin]:
    """A MAGEMin instance for the "mp" (metapelite) database."""
    with MAGEMin("mp") as mg:
        yield mg


def _phase(result, name):
    return result.solution_phases[result.ph_id[result.ph.index(name)]]


def test_solution_phase_info_needs_a_compute(mp: MAGEMin) -> None:
    """End-member names are set up by the first equilibrium."""
    with pytest.raises(MAGEMinComputeError, match="compute"):
        mp.solution_phase_info("g")
    mp.compute(8, 600, _FPWM, "mol")
    info = mp.solution_phase_info("g")
    assert info.name == "g"
    assert info.endmember_names == ("py", "alm", "spss", "gr", "kho")
    assert info.variable_names == ("x", "z", "m", "f")


def test_evaluation_needs_a_compute(mp: MAGEMin) -> None:
    with pytest.raises(MAGEMinComputeError, match="compute"):
        mp.evaluate_solution_phase("g", [0.2] * 5)
    with pytest.raises(MAGEMinComputeError, match="compute"):
        mp.minimize_solution_phase("g", [0.5] * 4)


def test_invalid_arguments_raise(mp: MAGEMin) -> None:
    mp.compute(8, 600, _FPWM, "mol")
    with pytest.raises(MAGEMinComputeError, match="unknown solution phase"):
        mp.evaluate_solution_phase("alm", [1.0])
    with pytest.raises(MAGEMinComputeError, match="5 end-member fractions"):
        mp.evaluate_solution_phase("g", [0.5, 0.5])
    with pytest.raises(MAGEMinComputeError, match="4 compositional variables"):
        mp.minimize_solution_phase("g", [0.5] * 3)
    with pytest.raises(MAGEMinComputeError, match="11 values"):
        mp.minimize_solution_phase("g", [0.5] * 4, gamma=[0.0] * 3)
    with pytest.raises(ValueError, match="positive"):
        mp.max_driving_force("g", starts=0)
    # mp's liq has 7 compositional variables: 6**7 starts is over the grid limit.
    with pytest.raises(ValueError, match="limit"):
        mp.max_driving_force("liq", starts=6)


def test_closed_instance_raises(require_library: None) -> None:
    from magemin.errors import MAGEMinClosedHandleError

    mg = MAGEMin("mp")
    mg.close()
    with pytest.raises(MAGEMinClosedHandleError):
        mg.solution_phase_info("g")


def test_sb_database_is_rejected(require_library: None) -> None:
    with MAGEMin("sb11") as mg:
        mg.compute(20, 1200, [38.1, 1.6, 2.8, 50.5, 6.0, 0.3], "mol")
        with pytest.raises(MAGEMinComputeError, match="THERMOCALC"):
            mg.minimize_solution_phase(mg.solution_phase_names[0], [0.5])


def test_minimum_against_equilibrium_gamma_is_the_stable_composition(mp: MAGEMin) -> None:
    """With the gamma of a garnet-bearing point, garnet's minimum is df = 0 at its composition."""
    result = mp.compute(8, 600, _FPWM, "mol")
    assert "g" in result.ph
    minimum = mp.max_driving_force("g")

    assert minimum.converged
    assert minimum.df == pytest.approx(0.0, abs=1e-6)
    assert minimum.p == pytest.approx(_phase(result, "g").em_frac, abs=1e-4)

    evaluation = mp.evaluate_solution_phase("g", minimum.p)
    assert evaluation.sf_ok
    assert evaluation.xeos == pytest.approx(minimum.xeos, abs=1e-8)
    assert evaluation.comp == pytest.approx(minimum.comp, abs=1e-8)
    plane = sum(c * g for c, g in zip(evaluation.comp, result.gamma, strict=True))
    assert evaluation.G - plane == pytest.approx(0.0, abs=1e-6)
    # Per formula unit: garnet has 3 Si.
    assert evaluation.comp[mp.oxide_names.index("SiO2")] == pytest.approx(3.0)


def test_driving_force_of_suppressed_garnet(require_library: None) -> None:
    """Overstepped garnet: negative below garnet-in, positive and growing above it."""
    affinity = {}
    with MAGEMin("mp", model_variants=2) as mg:
        for T in (550, 560, 570):
            mg.compute(6, T, _FPWM, "mol", suppress_phases=["g"])
            affinity[T] = mg.max_driving_force("g").driving_force * 1000 / 12  # J/mol O
    assert affinity[550] < 0 < affinity[560] < affinity[570]
    assert affinity[560] == pytest.approx(41.4, abs=5)
    assert affinity[570] == pytest.approx(119.2, abs=5)


def test_out_of_bounds_start_fails_and_is_skipped(mp: MAGEMin) -> None:
    mp.compute(8, 600, _FPWM, "mol")
    bad = [1.5, -0.3, 0.5, 0.5]
    minimum = mp.minimize_solution_phase("g", bad)
    assert minimum.status < 0
    assert not minimum.converged
    best = mp.max_driving_force("g", starts=[bad, [0.15] * 4])
    assert best.converged
    with pytest.raises(MAGEMinComputeError, match="no start"):
        mp.max_driving_force("g", starts=[bad])


def test_evaluation_leaves_later_equilibria_unchanged(mp: MAGEMin) -> None:
    mp.compute(6, 560, _FPWM, "mol", suppress_phases=["g"])
    for _ in range(3):
        mp.max_driving_force("g")
        mp.evaluate_solution_phase("g", [0.1, 0.6, 0.1, 0.1, 0.1])
    after = mp.compute(8, 600, _FPWM, "mol")
    with MAGEMin("mp") as fresh:
        expected = fresh.compute(8, 600, _FPWM, "mol")
    assert after.ph == expected.ph
    assert after.ph_frac == pytest.approx(expected.ph_frac, abs=1e-8)
    assert after.gamma == pytest.approx(expected.gamma, abs=1e-8)


def test_model_variants_validation(require_library: None) -> None:
    with pytest.raises(MAGEMinInitError, match="unknown model-variant switch"):
        MAGEMin("mp", model_variants={"spIlm": 0})
    with pytest.raises(MAGEMinInitError, match="must be one of"):
        MAGEMin("mp", model_variants={"mpIlm": -1})
    with pytest.raises(MAGEMinInitError, match="must be one of"):
        MAGEMin("mp", model_variants=True)
    with MAGEMin("mp") as mg:
        assert mg.model_variants == {}
    with MAGEMin("mp", model_variants={"mpIlm": 1}) as mg:
        assert mg.model_variants == {"mpIlm": 1}
    with MAGEMin("mp", model_variants=2) as mg:
        assert mg.model_variants == dict.fromkeys(("mbCpx", "mbIlm", "mpSp", "mpIlm"), 2)


def test_fixed_model_variant_decouples_suppression(require_library: None) -> None:
    """Automatic mode switches mp's ilm/sp variants on any suppression, moving garnet-in.

    At 6 kbar garnet-in of this pelite is ~510 C; suppressing only liq (absent there anyway)
    moves it to ~554 C in automatic mode, but not with the variants fixed to the default 0.
    """
    with MAGEMin("mp") as mg:
        assert "g" in mg.compute(6, 540, _FPWM, "mol").ph
        assert "g" not in mg.compute(6, 540, _FPWM, "mol", suppress_phases=["liq"]).ph
    with MAGEMin("mp", model_variants=0) as mg:
        assert "g" in mg.compute(6, 540, _FPWM, "mol", suppress_phases=["liq"]).ph


def test_multi_point_minimization_passes_model_variants(require_library: None) -> None:
    points = [Point(6, 540, _FPWM, "mol", suppress_phases=["liq"])] * 2
    auto = multi_point_minimization("mp", points, max_workers=2)
    fixed = multi_point_minimization("mp", points, model_variants=0, max_workers=2)
    assert all("g" not in r.ph for r in auto)
    assert all("g" in r.ph for r in fixed)


def test_pseudosection_keeps_model_variants(require_library: None, require_section: None) -> None:
    from magemin import Pseudosection

    section = Pseudosection.pt(
        "mp",
        (6, 6.5),
        (530, 545),
        _FPWM,
        "mol",
        quality="draft",
        suppress_phases=["liq"],
        model_variants=0,
    )
    fixed = dict.fromkeys(("mbCpx", "mbIlm", "mpSp", "mpIlm"), 0)
    assert section.options["model_variants"] == fixed
    assert section.rebuild(merge=["ilm"]).options["model_variants"] == fixed
    assert section.fields_with("g") == list(section.fields)
