"""Asymmetric-morphing input column of the lateral design plants (Plat3/Plat4).

Background (see docs/VERIFICATION.md): until this fix, linearize_gtm.m built
the etaa column as (B(:,4) - B(:,3))/2 of linmodel's lateral model, whose
inputs 3 and 4 were the *spoiler* groups. In gtm_design the span commands
travel in the FlapsLOB/FlapsROB slots, and the Morphing Mixer applies
etal = etas - etaa, etar = etas + etaa. The saved design data predate the fix.

The aerodynamic estimate below rebuilds control derivatives from the GTM
aero database and the mass model; it reproduces the saved Simulink spoiler
linearization to ~0.1 %, which validates it before it is used for morphing.
"""

import numpy as np
import pytest

from gtmlpv import data, lti, morph


@pytest.fixture(scope="module")
def grid_columns():
    d = data.load("sch_tas_trim", "sch_alp_trim")
    tas = data.pss_object(d["sch_tas_trim"])
    alpha = data.pss_object(d["sch_alp_trim"])
    aero = morph.AeroTables()
    plat3 = data.gridded("Plat3")
    out = []
    for idx, (_, alt, eta) in plat3.grid.points():
        cols = morph.lateral_input_columns(alpha[idx].D.item(), tas[idx].D.item(), alt, eta, aero)
        out.append((idx, plat3[idx].B[:, 2], cols))
    return out


def test_estimate_reproduces_saved_simulink_spoiler_derivatives():
    d = data.load("sch_tas_trim", "sch_alp_trim", "latdyn")
    idx = (6, 2, 2)  # 'latdyn' is the last point linearized: 120 kt SAS, 10000 ft, etas = 0
    alpha = data.pss_object(d["sch_alp_trim"])[idx].D.item()
    tas = data.pss_object(d["sch_tas_trim"])[idx].D.item()
    latdyn = data.ss_object(d["latdyn"])
    assert list(d["latdyn"].properties["InputName_"].ravel()) == ["Aileron", "Rudder", "L Spoiler", "R Spoiler"]
    cols = morph.lateral_input_columns(alpha, tas, 10000.0, 0.0)
    np.testing.assert_allclose(cols["spoiler_L"][1:], latdyn.B[1:3, 2], rtol=5e-3)
    np.testing.assert_allclose(cols["spoiler_R"][1:], latdyn.B[1:3, 3], rtol=5e-3)


def test_saved_design_column_is_the_differential_spoiler(grid_columns):
    """Provenance of the published data: Plat3(:,3) = (B_Rspoiler - B_Lspoiler)/2."""
    for idx, saved, cols in grid_columns:
        spoiler = 0.5 * (cols["spoiler_R"] - cols["spoiler_L"])
        np.testing.assert_allclose(saved[1:], spoiler[1:], rtol=5e-3, err_msg=str(idx))


def test_physical_etaa_effectiveness_has_opposite_roll_sign(grid_columns):
    """etaa > 0 lengthens the right wing: the aircraft rolls left (p_dot < 0).
    The saved design column predicts the opposite at every grid point."""
    for idx, saved, cols in grid_columns:
        true = cols["morph_R"] - cols["morph_L"]
        assert true[1] < 0, idx
        assert saved[1] > 0, idx


def test_saved_lateral_controllers_stay_stable_with_physical_column(grid_columns):
    """Impact check: rebuild OLlat3/OLlat4 with the physical etaa column and
    close the loop with the saved controllers (as the nonlinear simulation does)."""
    worst = {}
    for loop in ("lat3", "lat4"):
        L = data.loop(loop)
        for idx, saved, cols in grid_columns:
            P = L["plant"][idx]
            B = P.B.copy()
            B[:3, 2] = cols["morph_R"] - cols["morph_L"]
            if B.shape[0] == 4:
                B[3, 2] = 0.0  # phi_dot does not depend on the input
            OL = data.generalized_plant(loop, lti.StateSpace(P.A, B, P.C, P.D))
            for kind in ("K_lpv", "K_hinf"):
                T = lti.lft(OL, L[kind][idx], L["nmeas"], L["ncont"])
                assert T.is_stable(), (loop, kind, idx)
            T = lti.lft(OL, L["K_lpv"][idx], L["nmeas"], L["ncont"])
            worst[loop] = max(worst.get(loop, 0.0), lti.hinfnorm(T, rtol=1e-5)[0] / L["gamma_lpv"])
    # The LPV performance level is no longer guaranteed for the physical plant.
    assert worst["lat3"] > 1.0 and worst["lat4"] > 1.0
