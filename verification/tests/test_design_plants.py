"""The saved design plants follow the formulas in design/linearize_gtm.m."""

import numpy as np
import pytest

from gtmlpv import data


@pytest.fixture(scope="module")
def plants():
    trim = data.load("sch_tas_trim", "sch_alp_trim", "sch_pitch_trim")
    return {
        "lon2": data.gridded("Plon2"),
        "lon5": data.gridded("Plon5"),
        "lat3": data.gridded("Plat3"),
        "lat4": data.gridded("Plat4"),
        "tas": data.pss_object(trim["sch_tas_trim"]),
        "alpha": data.pss_object(trim["sch_alp_trim"]),
        "theta": data.pss_object(trim["sch_pitch_trim"]),
        "knots2fps": data.scalar("knots2fps"),
    }


def points(p):
    return [idx for idx, _ in p["lon2"].grid.points()]


def test_trim_points_are_level_flight(plants):
    # trimgtm_morph.m trims for gamma = 0; the altitude row below relies on it.
    for idx in points(plants):
        gamma = plants["theta"][idx].D.item() - plants["alpha"][idx].D.item()
        assert abs(gamma) < 1e-4, idx  # deg


def test_short_period_model_is_the_alpha_q_block_of_lon5(plants):
    for idx in points(plants):
        p2, p5 = plants["lon2"][idx], plants["lon5"][idx]
        np.testing.assert_array_equal(p2.A, p5.A[1:3, 1:3])
        np.testing.assert_array_equal(p2.B[:, 0], p5.B[1:3, 1])


def test_normal_acceleration_output(plants):
    # linearize_gtm.m: az = V*(A(alpha,alpha)*alpha + B(alpha,dele)*dele), V in ft/s.
    for idx in points(plants):
        p2 = plants["lon2"][idx]
        V = plants["tas"][idx].D.item() * plants["knots2fps"]
        assert p2.C[2, 0] == pytest.approx(V * p2.A[0, 0], rel=1e-12)
        assert p2.C[2, 1] == 0.0
        assert p2.D[2, 0] == pytest.approx(V * p2.B[0, 0], rel=1e-12)


def test_normal_acceleration_neglects_zq(plants):
    """Documented approximation (not changed): the exact kinematic output is
    az = V*(alpha_dot - q) = V*(A11*alpha + (A12 - 1)*q + B1*dele); the design
    keeps only the alpha and elevator terms. A12 stays within 3-9 % of one."""
    a12 = np.array([plants["lon2"][idx].A[0, 1] for idx in points(plants)])
    assert np.all((a12 > 0.9) & (a12 < 1.0))


def test_altitude_kinematics(plants):
    # h_dot = V*sin(theta - alpha) linearized about gamma = 0: [0 -V 0 V 0].
    for idx in points(plants):
        V = plants["tas"][idx].D.item() * plants["knots2fps"]
        np.testing.assert_allclose(plants["lon5"][idx].A[4], [0, -V, 0, V, 0], rtol=1e-12, atol=1e-9)


def test_lateral_models_and_roll_kinematics(plants):
    for idx in points(plants):
        p3, p4 = plants["lat3"][idx], plants["lat4"][idx]
        np.testing.assert_array_equal(p3.A, p4.A[:3, :3])
        np.testing.assert_array_equal(p3.B, p4.B[:3])
        # phi_dot = p + tan(theta0)*r: phi is in rad (Ps converts it with r2d).
        theta0 = np.deg2rad(plants["theta"][idx].D.item())
        np.testing.assert_allclose(p4.A[3], [0, 1, np.tan(theta0), 0], atol=1e-6)
