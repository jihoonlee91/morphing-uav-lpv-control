"""Span-morphing physics of the GTM-T2 model, re-derived outside Simulink.

* :func:`morphing_effect` ports ``mfiles/morphing_effect.m`` (the same code is
  embedded in the ``MorphingEffectsInertia`` block of ``gtm_design.mdl``);
  ``corrected=False`` reproduces the 2022 version (the saved design) line for line.
* :func:`lateral_input_columns` estimates the lateral-directional control
  derivatives of left/right span morphing (and of the spoilers, as a check)
  from the aerodynamic database, the mass model, and rigid-body kinematics.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.io as sio
from scipy.interpolate import RegularGridInterpolator

from .data import AERO_FILE

LB2SLUG = 1 / 32.174
G0 = 32.174  # ft/s^2

# AC_baseparams_T2.m
MASS_LB = 57.75
S_REF = 5.9018  # ft^2
CBAR = 0.9153  # ft
SPAN = 6.8488  # ft
LE_MAC = 4.5462  # ft
CG_POS0 = np.array([-(LE_MAC + CBAR * 0.2199), -0.1416 / 12, -0.9761])  # ft, ARS
REF_CG = np.array([-(LE_MAC + CBAR * 0.25), 0.0, -0.9401])  # ft, ARS (aero moment reference)
INERTIA0 = np.array([1.221, 4.655, 5.587, 0.274, 0.0, 0.006])  # Ixx Iyy Izz Ixz Iyz Ixy, slug-ft^2

# DamageModels_T2.m, case 4 "25% Left Wing Off": the wing-tip segment that morphs.
TIP_DWEIGHT_LB = -0.81
TIP_DCG = np.array([0.148, 0.628, 0.032]) / 12  # ft
TIP_DINERTIA = np.array([-0.25821, -0.01727, -0.27400, -0.00295, -0.01346, -0.05998])

SWEEP = np.deg2rad(28.43)
DIHEDRAL = np.deg2rad(5.0)


def inertia_matrix(v: np.ndarray) -> np.ndarray:
    """GTM convention: [Ixx Iyy Izz Ixz Iyz Ixy] -> tensor with -products off-diagonal."""
    ixx, iyy, izz, ixz, iyz, ixy = v
    return np.array([[ixx, -ixy, -ixz], [-ixy, iyy, -iyz], [-ixz, -iyz, izz]])


def _parallel_axis(m: float, r: np.ndarray) -> np.ndarray:
    r = np.asarray(r, dtype=float).reshape(3)
    return m * (r @ r * np.eye(3) - np.outer(r, r))


def tip_displacements(eta_l: float, eta_r: float, x_angle: float = SWEEP) -> tuple[np.ndarray, np.ndarray]:
    """Displacement of the left/right tip segments (ft) as coded in morphing_effect.m.

    eta is in percent of the semi-span b/2 (eta = -25 retracts the tip by b/8).
    The x shift uses tan(x_angle): the leading-edge sweep, as in the papers and
    the current code; the 2022 code (saved design) used the dihedral,
    ``x_angle=DIHEDRAL``.
    """
    b, gam, lam = SPAN, DIHEDRAL, SWEEP
    tx = np.tan(x_angle)
    drl = -(eta_l / 25) * np.array([b * tx / 8, b / 8, b * np.tan(gam) / (8 * np.cos(lam))])
    drr = -(eta_r / 25) * np.array([b * tx / 8, -b / 8, b * np.tan(gam) / (8 * np.cos(lam))])
    return drl, drr


@dataclass(frozen=True)
class MassModel:
    m: float  # total mass, slug
    ml: float  # left tip mass
    mr: float
    mb: float  # rest of the aircraft
    rcm: np.ndarray  # nominal CG
    rl: np.ndarray  # nominal CG of the left tip
    rr: np.ndarray
    rb: np.ndarray
    Jl: np.ndarray  # left-tip inertia about its own CG (physical, i.e. positive definite)
    Jr: np.ndarray
    Jb: np.ndarray  # rest of the aircraft about its own CG


def mass_model() -> MassModel:
    """Three-body split implied by the GTM 25 %-wing-tip-off damage data."""
    m = MASS_LB * LB2SLUG
    ml = mr = -TIP_DWEIGHT_LB * LB2SLUG
    mb = m - ml - mr
    rcm = CG_POS0.copy()
    rl = rcm - (m / ml - 1) * TIP_DCG  # CG of the removed tip (mass balance)
    rr = np.diag([1, -1, 1]) @ rl
    rb = (m * rcm - ml * rl - mr * rr) / mb
    Jbar = inertia_matrix(INERTIA0)
    dJ = inertia_matrix(TIP_DINERTIA)
    rdam = rcm + TIP_DCG
    # J_damaged (about rdam) - J_nominal (about rcm) = dJ, with J_l about its own CG:
    Jl = (-dJ - _parallel_axis(ml, rl - rcm) - _parallel_axis(mb, rb - rcm) - _parallel_axis(mr, rr - rcm)
          + _parallel_axis(mb, rb - rdam) + _parallel_axis(mr, rr - rdam))
    M = np.diag([1, -1, 1])
    Jr = M @ Jl @ M
    Jb = (Jbar - Jl - _parallel_axis(ml, rl - rcm) - Jr - _parallel_axis(mr, rr - rcm)
          - _parallel_axis(mb, rb - rcm))
    return MassModel(m, ml, mr, mb, rcm, rl, rr, rb, Jl, Jr, Jb)


def morphing_effect(eta_l: float, eta_r: float, corrected: bool = False,
                    x_angle: float | None = None) -> tuple[np.ndarray, np.ndarray]:
    """[dIxx dIyy dIzz dIxz dIyz dIxy] (slug-ft^2) and dCG (ft) for left/right morphing.

    ``corrected=False`` follows the 2022 morphing_effect.m (saved design)
    exactly; ``corrected=True`` is the current code, with the fixes described in
    docs/VERIFICATION.md (body inertia about its own CG, positive-definite tip
    inertia, tip x shift along the sweep). ``x_angle`` overrides the angle of
    the tip x shift (to separate the two fixes in the tests).
    """
    mm = mass_model()
    if x_angle is None:
        x_angle = SWEEP if corrected else DIHEDRAL
    drl, drr = tip_displacements(eta_l, eta_r, x_angle)
    drcm = (mm.ml / mm.m) * drl + (mm.mr / mm.m) * drr
    rcm = mm.rcm + drcm
    rl, rr, rb = mm.rl + drl, mm.rr + drr, mm.rb
    if corrected:
        Jl, Jr, Jb = mm.Jl, mm.Jr, mm.Jb
    else:
        # morphing_effect.m: Jlbar is negated after it is formed, and Jbbar
        # keeps the body's parallel-axis term about the nominal CG.
        M = np.diag([1, -1, 1])
        Jl = -mm.Jl
        Jr = M @ Jl @ M
        Jb = (inertia_matrix(INERTIA0) - Jl - _parallel_axis(mm.ml, mm.rl - mm.rcm) - Jr
              - _parallel_axis(mm.mr, mm.rr - mm.rcm))
    J = (Jl + _parallel_axis(mm.ml, rl - rcm) + Jb + _parallel_axis(mm.mb, rb - rcm)
         + Jr + _parallel_axis(mm.mr, rr - rcm))
    dJ = J - inertia_matrix(INERTIA0)
    dinertia = np.array([dJ[0, 0], dJ[1, 1], dJ[2, 2], -dJ[0, 2], -dJ[1, 2], -dJ[0, 1]])
    return dinertia, drcm


def layer1atm_density(alt_ft: float) -> float:
    """Air density (slug/ft^3) from mfiles/layer1atm.m (1976 standard atmosphere, layer 1)."""
    r, g, re = 1716.55915670803, 32.17405, 20855531.5
    tsl, psl = 288.15 * 1.8, 2116.22
    rm2ft = 1000.0 / 0.3048
    h = re * alt_ft / (re + alt_ft)
    h = min(max(h, 0.0), 11 * rm2ft)
    a1 = -6.5 * 1.8 / rm2ft
    t1 = tsl + a1 * h
    p1 = (t1 / tsl) ** (-g / r / a1) * psl
    return p1 / (r * t1)


class AeroTables:
    """Lookups into T2_polynomial_aerodatabase.mat with Simulink's linear interpolation/extrapolation."""

    def __init__(self) -> None:
        db = sio.loadmat(str(AERO_FILE), squeeze_me=True, struct_as_record=False)
        spo = db["dC6_spo"]
        self._spo = RegularGridInterpolator((spo.alpha, spo.beta, spo.spo), spo.data, bounds_error=False, fill_value=None)
        dmg = db["dC6_damage"].bas
        case = int(np.flatnonzero(np.asarray(db["dC6_damage"].cases) == "Left Wingtip(25%) Off")[0])
        self._tip = RegularGridInterpolator((dmg.alpha, dmg.beta), dmg.data[:, :, case, :], bounds_error=False, fill_value=None)

    def spoiler_right(self, alpha: float, beta: float, delta: float) -> np.ndarray:
        """dC6 of the right spoiler pair (inboard + outboard gains sum to one)."""
        return self._spo([alpha, beta, delta])[0]

    def wingtip_off(self, alpha: float, beta: float) -> np.ndarray:
        """dC6 of the GTM 'Left Wingtip(25%) Off' damage case."""
        return self._tip([alpha, beta])[0]


NEGATE_LATERAL = np.array([1, -1, 1, -1, 1, -1])


def lateral_input_columns(alpha_deg: float, tas_kt: float, alt_ft: float, eta_s: float,
                          aero: AeroTables | None = None) -> dict[str, np.ndarray]:
    """Columns of d[beta_dot, p_dot, r_dot]/du at a wings-level trim point (beta = 0).

    Inputs: 'spoiler_L', 'spoiler_R' (per deg), 'morph_L', 'morph_R' (per % of
    semi-span). Morphing acts on the aerodynamics as -eta/25 times the GTM
    25 %-wing-tip-off increment (right side mirrored), as wired in the Flaps
    subsystem of gtm_design.mdl, and moves the CG laterally (mass model above).
    """
    aero = aero or AeroTables()
    V = tas_kt * 1.68781
    qbar = 0.5 * layer1atm_density(alt_ft) * V**2
    m = MASS_LB * LB2SLUG
    dinertia, dcg = morphing_effect(eta_s, eta_s)
    J = inertia_matrix(INERTIA0) + inertia_matrix(dinertia)
    rcg = CG_POS0 + dcg
    lever = REF_CG - rcg
    weight_body = m * G0 * np.array([-np.sin(np.deg2rad(alpha_deg)), 0.0, np.cos(np.deg2rad(alpha_deg))])

    def rates(dC6: np.ndarray, dcg_shift: np.ndarray | None = None) -> np.ndarray:
        F = qbar * S_REF * dC6[:3]
        M = qbar * S_REF * np.array([SPAN * dC6[3], CBAR * dC6[4], SPAN * dC6[5]]) + np.cross(lever, F)
        if dcg_shift is not None:
            # Moving the CG under the trimmed aero + thrust force (= -weight): dM = dr x W.
            M = M + np.cross(dcg_shift, weight_body)
        pqr_dot = np.linalg.solve(J, M)
        return np.array([F[1] / (m * V), pqr_dot[0], pqr_dot[2]])

    delta = 1e-3
    spo_r = (aero.spoiler_right(alpha_deg, 0.0, delta) - aero.spoiler_right(alpha_deg, 0.0, 0.0)) / delta
    spo_l = NEGATE_LATERAL * spo_r  # mirrored table at beta = 0
    tip = aero.wingtip_off(alpha_deg, 0.0)
    morph_l = -tip / 25  # left increment = (-eta_l/25) * dC6_tip
    morph_r = -(NEGATE_LATERAL * tip) / 25
    ml = -TIP_DWEIGHT_LB * LB2SLUG
    # Same mass model as the saved design's linearization (2022 code).
    drl, _ = tip_displacements(1.0, 0.0, DIHEDRAL)
    _, drr = tip_displacements(0.0, 1.0, DIHEDRAL)
    return {
        "spoiler_L": rates(spo_l),
        "spoiler_R": rates(spo_r),
        "morph_L": rates(morph_l, (ml / m) * drl),
        "morph_R": rates(morph_r, (ml / m) * drr),
    }
