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
        new, _ = morph.morphing_effect(*eta, corrected=True)
        np.testing.assert_allclose(old - new, offset, atol=1e-12)
    assert offset[1] / morph.INERTIA0[1] == pytest.approx(2.46e-4, rel=1e-2)


def test_wing_tip_data_note():
    """Data note (not changed): the GTM '25 % wing tip off' case implies a tip CG
    0.27 ft outboard of the wing tip and an indefinite tip inertia. The tips'
    own inertia cancels out of dinertia (they only translate), so this does
    not affect the model, but the data cannot describe a physical tip alone."""
    mm = morph.mass_model()
    assert abs(mm.rl[1]) > morph.SPAN / 2
    assert np.linalg.eigvalsh(mm.Jl).min() < 0
