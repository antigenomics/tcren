"""Configurable per-interface potentials (S1): TCRen2 is the default, overrides take effect."""

from __future__ import annotations

from pathlib import Path

import pytest

pytest.importorskip("arda")

from tcren.pipeline import _resolve_potentials, run, score_row  # noqa: E402
from tcren.potential import mj, tcren, tcren2  # noqa: E402

_FIXTURE = Path(__file__).resolve().parents[1] / "assets" / "pdb" / "1ao7.pdb"


def test_resolve_defaults_match_interface_potential():
    # The TCR:peptide default is TCRen2 as of 2.11.0; it was karnaukhov2022 before, which is
    # why every score computed by an earlier release moved.
    resolved = _resolve_potentials(None)
    assert resolved["tcr_peptide"].name == tcren2().name
    assert resolved["tcr_peptide"].name != tcren().name
    assert resolved["tcr_mhc"].name == mj().name
    assert resolved["peptide_mhc"].name == mj().name


def test_default_equals_explicit_equal_mapping():
    # Default (None) must reproduce the explicit per-interface family mapping byte-for-byte.
    res_default = run(_FIXTURE, superimpose=False)
    res_explicit = run(
        _FIXTURE,
        superimpose=False,
        potentials={"tcr_peptide": "tcren2", "tcr_mhc": "mj", "peptide_mhc": "mj"},
    )
    assert res_default.scores == res_explicit.scores


def test_swapping_tcr_mhc_to_tcren_changes_score():
    res_default = run(_FIXTURE, superimpose=False)
    res_swapped = run(_FIXTURE, superimpose=False, potentials={"tcr_mhc": "karnaukhov2022"})
    # The TCR↔MHC interface now uses TCRen instead of MJ, so its energy must change.
    assert res_swapped.scores["tcr_mhc"] != res_default.scores["tcr_mhc"]
    # The other interfaces keep their default potential and are unchanged.
    assert res_swapped.scores["tcr_peptide"] == res_default.scores["tcr_peptide"]
    assert res_swapped.scores["peptide_mhc"] == res_default.scores["peptide_mhc"]


def test_intra_peptide_term_is_off_by_default():
    scores = run(_FIXTURE, superimpose=False).scores
    assert "peptide_internal" not in scores
    assert "Phi_pep_int" not in score_row(run(_FIXTURE, superimpose=False))


def test_intra_weight_reports_the_term_raw_and_folds_it_into_the_total():
    default = run(_FIXTURE, superimpose=False)
    weighted = run(_FIXTURE, superimpose=False, intra_weight=3.0)
    # The three interface energies are untouched; only the total absorbs the new term.
    for iface in ("tcr_peptide", "tcr_mhc", "peptide_mhc"):
        assert weighted.scores[iface] == default.scores[iface]
    term = weighted.scores["peptide_internal"]
    assert term != 0.0
    # the term enters the total on the same normalised scale as the three interfaces, so its
    # weight means the same thing whichever potential scores it
    scale = _resolve_potentials(None)["peptide_internal"].scale()
    assert weighted.scores["total"] == pytest.approx(default.scores["total"] + 3.0 * term / scale)
    assert score_row(weighted)["Phi_pep_int"] == term


def test_intra_peptide_potential_defaults_to_mj_and_is_overridable():
    assert _resolve_potentials(None)["peptide_internal"].name == mj().name
    default = run(_FIXTURE, superimpose=False, intra_weight=1.0)
    swapped = run(_FIXTURE, superimpose=False, intra_weight=1.0,
                  potentials={"peptide_internal": "keskin"})
    assert swapped.scores["peptide_internal"] != default.scores["peptide_internal"]
    assert swapped.scores["tcr_peptide"] == default.scores["tcr_peptide"]


def test_tcren2_em_resolves_by_name():
    # `tcren2_em` shipped in 3.4.0 as a Python loader only, so every CLI option that resolves a
    # potential -- `-p`, `--tcr-peptide-potential`, `--coupling-matrix` -- fell through to a path
    # lookup and reported "FileNotFoundError: tcren2_em". _BUNDLED_POTENTIALS is the one map.
    from tcren.potential import tcren2_em

    resolved = _resolve_potentials({"tcr_peptide": "tcren2_em"})
    assert resolved["tcr_peptide"].name == tcren2_em().name
    # It is a different matrix from the default, or the arm would not be worth having.
    assert resolved["tcr_peptide"].name != tcren2().name


def test_tcren2_em_reaches_the_potts_pin():
    # The Potts pin keeps its OWN loader dict, so the two can drift; centred_potential is the
    # entry point `potts fit --coupling-matrix` resolves against.
    import numpy as np

    from tcren.potts import centred_potential

    em = centred_potential("tcren2_em")
    assert em.shape == (20, 20)
    assert not np.allclose(em, centred_potential("tcren2"))


def test_dated_potentials_are_distinct():
    def matrix(key):
        return _resolve_potentials({"tcr_peptide": key})["tcr_peptide"].matrix

    assert matrix("native141226").equals(tcren2().matrix)
    assert matrix("native2026").equals(matrix("released_tcren2"))
    assert not matrix("native2026").equals(tcren2().matrix)
    assert not matrix("original_tcren").equals(tcren().matrix)
    assert matrix("original_tcren")["value"][0] == pytest.approx(-0.159821530034949)


def test_released_matrix_keeps_native2026_normalization():
    res = run(_FIXTURE, superimpose=False, potentials={"tcr_peptide": "released_tcren2"})
    scores = res.scores
    assert scores["total"] == pytest.approx(
        scores["tcr_peptide"] / 1.6389607864045381
        + scores["tcr_mhc"] / 1.869741515813002
        + scores["peptide_mhc"] / 4.301317384887072
    )
