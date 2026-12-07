"""Independent re-check of the saved LPV and pointwise H-infinity designs.

Data: GTM_DesignSim/gtm_design/data/lpv_design_result.mat, written by
lpv_design.m. Nothing here calls MATLAB, LPVTools, or an LMI solver: the
closed loops are rebuilt from the saved state-space data, norms come from the
Hamiltonian test, and the LPV certificate is evaluated as plain eigenvalues.
"""

import numpy as np
import pytest

from gtmlpv import data, lpvlmi, lti

LOOPS = list(data.LOOPS)


@pytest.fixture(scope="module", params=LOOPS)
def loop(request):
    out = data.loop(request.param)
    out["name"] = request.param
    return out


def closed_loops(loop, which):
    K = loop[which]
    for idx, P in loop["olic"].items():
        yield idx, lti.lft(P, K[idx], loop["nmeas"], loop["ncont"])


def test_scheduling_grid_matches_trim_gtm():
    # trim_gtm.m: sas_grid = 60:10:120, alt_grid = 0:5000:10000, mor_grid = -25:12.5:0
    grid = data.gridded("Plon2").grid
    assert grid.names == ("rho1_sas_param", "rho2_alt_param", "rho3_mor_param")
    np.testing.assert_array_equal(grid.values[0], np.arange(60, 121, 10))
    np.testing.assert_array_equal(grid.values[1], [0, 5000, 10000])
    np.testing.assert_array_equal(grid.values[2], [-25, -12.5, 0])
    assert np.prod(grid.shape) == 63


def test_lpv_design_is_rate_unbounded():
    # lpvsyn(P, nmeas, ncon) with three arguments: rate bounds [-inf, inf],
    # i.e. stability must hold for arbitrarily fast scheduling.
    for name in LOOPS:
        rb = data.load(data.LOOPS[name][1])[data.LOOPS[name][1]].properties["DomainPrivate"].properties["IVRateBounds"]
        assert np.all(np.isinf(rb)), name


def test_pointwise_hinf_closed_loops_are_stable_and_match_saved_gamma(loop):
    for idx, T in closed_loops(loop, "K_hinf"):
        assert T.is_stable(), f"{loop['name']} H-inf closed loop unstable at {idx}"
        gamma, _ = lti.hinfnorm(T, rtol=1e-7)
        saved = loop["gamma_hinf"][idx]
        assert gamma == pytest.approx(saved, rel=1e-5), (loop["name"], idx)


def test_frozen_lpv_closed_loops_are_stable_and_within_gamma(loop):
    for idx, T in closed_loops(loop, "K_lpv"):
        assert T.is_stable(), f"{loop['name']} LPV closed loop unstable at {idx}"
        assert lti.hinf_below(T, loop["gamma_lpv"] * (1 + 1e-9)), (loop["name"], idx)


def test_lpv_gamma_respects_lpvsyn_backoff(loop):
    # lpvsyn 'BackOff': stage 2 relaxes stage 1's minimum by at most 20 %.
    info = data.lpv_info(loop["name"])
    assert info["MinGamma"] <= loop["gamma_lpv"] <= 1.2 * info["MinGamma"] * (1 + 1e-9)


def test_lpv_lyapunov_certificate_holds_on_whole_grid(loop):
    """The constant X, Y saved by lpvsyn satisfy its LMIs at all 63 points.

    This is the actual guarantee of a rate-unbounded LPV design: one pair of
    Lyapunov matrices for every grid point, hence an induced L2 gain below
    gamma for any parameter trajectory over the grid, however fast.
    """
    info = data.lpv_info(loop["name"])["Stage2Info"]
    X, Y = info["X"], info["Y"]
    # Constant over the grid (no parameter dependence).
    assert np.ptp(X.reshape(*X.shape[:2], -1), axis=2).max() == 0
    assert np.ptp(Y.reshape(*Y.shape[:2], -1), axis=2).max() == 0
    plants = lpvlmi.lpvsyn_plants([P for _, P in loop["olic"].items()], loop["nmeas"], loop["ncont"])
    X0 = X.reshape(*X.shape[:2], -1)[:, :, 0]
    Y0 = Y.reshape(*Y.shape[:2], -1)[:, :, 0]
    margins = lpvlmi.check_lmis(plants, X0, Y0, loop["gamma_lpv"], loop["nmeas"], loop["ncont"])
    assert margins.feasible, margins
    # ...and the check is not vacuous: the same X, Y do not certify 0.9 * gamma.
    tighter = lpvlmi.check_lmis(plants, X0, Y0, 0.9 * loop["gamma_lpv"], loop["nmeas"], loop["ncont"])
    assert not tighter.feasible


def test_generalized_plant_rebuild_matches_saved():
    """The Python sysic port rebuilds the saved OL models (used by test_morph_input_column.py)."""
    w = np.logspace(-3, 3, 31)
    for loop in data.LOOPS:
        L = data.loop(loop)
        for idx in [(0, 0, 0), (3, 1, 1), (6, 2, 2)]:
            OL = data.generalized_plant(loop, L["plant"][idx])
            ref = L["olic"][idx]
            assert OL.nstates == ref.nstates
            G, Gref = OL.freqresp(w), ref.freqresp(w)
            assert np.max(np.abs(G - Gref)) <= 1e-5 * np.max(np.abs(Gref)), (loop, idx)
