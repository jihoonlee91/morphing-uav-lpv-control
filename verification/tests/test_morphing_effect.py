"""Mass-property model of span morphing (mfiles/morphing_effect.m)."""

import numpy as np
import pytest

from gtmlpv import morph


def parallel_axis_change(eta_l, eta_r):
    """Rigidly translated tips: only the parallel-axis terms change."""
    mm = morph.mass_model()
    drl, drr = morph.tip_displacements(eta_l, eta_r)
    rl, rr = mm.rl + drl, mm.rr + drr
    rcm = (mm.ml * rl + mm.mr * rr + mm.mb * mm.rb) / mm.m
    S = morph._parallel_axis
    dJ = (S(mm.ml, rl - rcm) - S(mm.ml, mm.rl - mm.rcm) + S(mm.mr, rr - rcm) - S(mm.mr, mm.rr - mm.rcm)
          + S(mm.mb, mm.rb - rcm) - S(mm.mb, mm.rb - mm.rcm))
    return np.array([dJ[0, 0], dJ[1, 1], dJ[2, 2], -dJ[0, 2], -dJ[1, 2], -dJ[0, 1]]), rcm - mm.rcm


@pytest.mark.parametrize("eta", [(0, 0), (-25, -25), (-25, 0), (-3, -17), (-12.5, -12.5)])
def test_corrected_model_matches_parallel_axis_formula(eta):
    dI, dCG = morph.morphing_effect(*eta, corrected=True)
    dI_ref, dCG_ref = parallel_axis_change(*eta)
    np.testing.assert_allclose(dCG, dCG_ref, atol=1e-14)
    np.testing.assert_allclose(dI, dI_ref, atol=1e-12)


def test_published_model_had_a_constant_inertia_offset():
    """Before the fix, the body's parallel-axis term was counted twice: dinertia
    at eta = [0 0] equalled mb*S(rb - rcm), e.g. +0.025 % of Iyy, +0.086 % of Ixz."""
    mm = morph.mass_model()
    S = morph._parallel_axis(mm.mb, mm.rb - mm.rcm)
    offset = np.array([S[0, 0], S[1, 1], S[2, 2], -S[0, 2], -S[1, 2], -S[0, 1]])
    for eta in [(0, 0), (-25, -25), (-25, 0)]:
        old, _ = morph.morphing_effect(*eta, corrected=False)
        new, _ = morph.morphing_effect(*eta, corrected=True, x_angle=morph.DIHEDRAL)  # same tip geometry
        np.testing.assert_allclose(old - new, offset, atol=1e-12)
    assert offset[1] / morph.INERTIA0[1] == pytest.approx(2.46e-4, rel=1e-2)


def test_tip_x_shift_follows_the_sweep():
    """The papers (Eq. (24) of the Sensors 2023 paper, Eq. (3.24) of the
    dissertation) move each tip along the swept wing: x shift b*tan(sweep)/8 per
    25 %. The 2022 code used tan(dihedral), so at full retraction of one tip the
    CG moved about 0.6 % MAC less in x."""
    mm = morph.mass_model()
    _, new = morph.morphing_effect(-25, 0, corrected=True)
    _, old = morph.morphing_effect(-25, 0, corrected=False)
    expected = (mm.ml / mm.m) * morph.SPAN / 8 * (np.tan(morph.SWEEP) - np.tan(morph.DIHEDRAL))
    assert new[0] - old[0] == pytest.approx(expected, rel=1e-12)
    assert (new[0] - old[0]) / morph.CBAR == pytest.approx(0.0060, abs=2e-4)
    np.testing.assert_array_equal(new[1:], old[1:])


def test_quoted_cg_travel_comes_from_the_2022_code():
    """Both papers quote a fore-aft CM travel of 'up to 0.23 % MAC' (nominal
    static margin 3.01 % MAC). That is what the 2022 code gives at full symmetric
    retraction; their own tip equation gives 1.42 % MAC, forward."""
    _, old = morph.morphing_effect(-25, -25, corrected=False)
    _, new = morph.morphing_effect(-25, -25, corrected=True)
    assert 100 * old[0] / morph.CBAR == pytest.approx(0.23, abs=5e-3)
    assert 100 * new[0] / morph.CBAR == pytest.approx(1.42, abs=5e-3)


def test_wing_tip_data_note():
    """Data note (not changed): the GTM '25 % wing tip off' case implies a tip CG
    0.27 ft outboard of the wing tip and an indefinite tip inertia. The tips'
    own inertia cancels out of dinertia (they only translate), so this does
    not affect the model, but the data cannot describe a physical tip alone."""
    mm = morph.mass_model()
    assert abs(mm.rl[1]) > morph.SPAN / 2
    assert np.linalg.eigvalsh(mm.Jl).min() < 0
