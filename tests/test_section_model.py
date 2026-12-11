import pytest

from magemin import Pseudosection
from magemin._section import axes
from magemin._section.model import MageminModel, phase_sample

PHASES = ["q", "ilm", "hem", "mu", "pat"], [0.5, 0.01, 0.02, 0.2, 0.1]


def test_coexisting_compositions_are_numbered():
    sample = phase_sample("mp", *PHASES)
    assert set(sample.modes) == {"q", "ilm", "ilm#2", "mu", "mu#2"}
    # The smaller one is numbered second, as it is the one that vanishes.
    assert sample.modes["ilm"] > sample.modes["ilm#2"]
    assert sample.names == {"q", "ilm", "hem", "mu", "pat"}


def test_merge_affects_only_the_named_model():
    sample = phase_sample("mp", *PHASES, merge=["ilm"])
    assert set(sample.modes) == {"q", "ilm", "mu", "mu#2"}
    assert sample.modes["ilm"] == 0.03
    assert sample.names == {"q", "ilm", "mu", "pat"}


# A metapelite at 9.92 kbar and 577 °C: muscovite and paragonite coexist, but
# MAGEMin 2.1.1 returns paragonite alone. mp oxide order, mol.
SOLVUS_BULK = [48.696, 8.787, 0.879, 4.985, 11.377, 1.938, 2.377, 1.655, 0.01, 1.376, 17.93]


def _model(**kwargs):
    mapping = axes.pt_mapping((9.92, 10.92), (577, 578), SOLVUS_BULK, "mol")
    return MageminModel("mp", mapping, **kwargs)


def test_check_solvus_restores_a_missed_composition(require_library):
    checked = _model(check_solvus=True)
    try:
        assert {"mu", "pat"} <= checked(0.0, 0.0).names
        assert {"mu", "mu#2"} <= checked(0.0, 0.0).modes.keys()
    finally:
        checked.close()
    plain = _model()
    try:
        assert "pat" in plain(0.0, 0.0).names
    finally:
        plain.close()


def test_check_solvus_needs_a_tc_database(require_library):
    with pytest.raises(ValueError, match="needs a tc database"):
        MageminModel("sb21", _model().mapping, check_solvus=True)


def test_check_solvus_removes_a_false_field(require_library, require_section):
    def build(**kwargs):
        return Pseudosection.pt(
            "mp", (9.4, 10.4), (565, 590), SOLVUS_BULK, "mol", quality="draft", **kwargs
        )

    ps = build(check_solvus=True)
    assert ps.report["solvus_corrections"] > 0
    muscovite = ps.field_at(T=577, P=9.92)
    assert {"mu", "pat"} <= set(muscovite.assemblage)
    # A rebuild keeps the check, or drops it and computes afresh.
    assert "solvus_corrections" in ps.rebuild().report
    plain = ps.rebuild(check_solvus=False)
    assert "solvus_corrections" not in plain.report
    assert plain._model.cache is not ps._model.cache
