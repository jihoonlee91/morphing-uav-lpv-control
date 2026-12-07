"""Read the saved MATLAB design (``data/lpv_design_result.mat``) without MATLAB.

The file stores Control System Toolbox objects (``ss``, ``tf``) and LPVTools
objects (``pss``, ``pmat``, ``rgrid``) as MCOS opaque objects. The ``mat-io``
package (``pip install mat-io``) decodes their saved properties; this module
turns them into plain NumPy arrays and :class:`~gtmlpv.lti.StateSpace` grids.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np

from .lti import StateSpace, append, tf_to_ss

REPO_ROOT = Path(__file__).resolve().parents[2]
DESIGN_DIR = REPO_ROOT / "GTM_DesignSim" / "gtm_design"
RESULT_FILE = DESIGN_DIR / "data" / "lpv_design_result.mat"
AERO_FILE = DESIGN_DIR / "config" / "T2_polynomial_aerodatabase.mat"

# The four loops designed in lpv_design.m:
#   name   plant    generalized plant  LPV controller  pointwise Hinf     nmeas ncont
LOOPS = {
    "lon2": ("Plon2", "OLlon2", "Klon2lpvu", "Klon2hinf", 3, 1),  # longitudinal CAS (normal accel.)
    "lat3": ("Plat3", "OLlat3", "Klat3lpvu", "Klat3hinf", 3, 3),  # lateral-directional CAS (beta, p)
    "lon5": ("Plon5", "OLlon5", "Klon5lpvu", "Klon5hinf", 5, 2),  # longitudinal autopilot (V, h)
    "lat4": ("Plat4", "OLlat4", "Klat4lpvu", "Klat4hinf", 4, 3),  # lateral-directional autopilot (beta, phi)
}


def _props(obj):
    return obj.properties


def _ssdata_to_statespace(ssdata) -> StateSpace:
    p = _props(ssdata)
    delay = p["Delay"]
    for key in delay.dtype.names:
        if np.any(np.asarray(delay[key][0, 0], dtype=float)):
            raise NotImplementedError("models with time delays are not supported")
    if np.asarray(p["e"]).size:
        raise NotImplementedError("descriptor models are not supported")
    return StateSpace(p["a"], p["b"], p["c"], p["d"])


def ss_object(obj) -> StateSpace | np.ndarray:
    """Decode a MATLAB ``ss`` (scalar or array) into StateSpace (or an object array of them)."""
    if obj.classname != "ss":
        raise TypeError(f"expected ss, got {obj.classname}")
    data = _props(obj)["Data_"]
    if isinstance(data, np.ndarray):
        out = np.empty(data.shape, dtype=object)
        for idx in np.ndindex(data.shape):
            out[idx] = _ssdata_to_statespace(data[idx])
        return out
    return _ssdata_to_statespace(data)


def tf_object(obj) -> StateSpace:
    """Decode a MATLAB ``tf`` (diagonal MIMO allowed, as built with ``blkdiag``)."""
    if obj.classname != "tf":
        raise TypeError(f"expected tf, got {obj.classname}")
    data = _props(obj)["Data_"]
    p = _props(data)
    num, den = p["num"], p["den"]
    ny, nu = num.shape
    blocks = []
    for i in range(ny):
        for j in range(nu):
            if i != j and np.any(num[i, j]):
                raise NotImplementedError("only diagonal tf matrices are supported")
    for i in range(min(ny, nu)):
        blocks.append(tf_to_ss(np.ravel(num[i, i]), np.ravel(den[i, i])))
    return append(*blocks)


@dataclass(frozen=True)
class Grid:
    """Rectangular scheduling grid of an LPVTools ``rgrid``."""

    names: tuple[str, ...]
    values: tuple[np.ndarray, ...]

    @property
    def shape(self) -> tuple[int, ...]:
        return tuple(v.size for v in self.values)

    def points(self):
        """Yield (index tuple, parameter tuple) in MATLAB column-major order."""
        for idx in np.ndindex(*self.shape[::-1]):
            idx = idx[::-1]
            yield idx, tuple(float(v[i]) for v, i in zip(self.values, idx))


def rgrid_object(obj) -> Grid:
    p = _props(obj)
    names = tuple(str(np.ravel(n)[0]) for n in np.ravel(p["IVName"]))
    values = tuple(np.ravel(np.asarray(v, dtype=float)) for v in np.ravel(p["IVData"]))
    return Grid(names, values)


@dataclass(frozen=True)
class GriddedSystem:
    """An LPVTools ``pss``: one StateSpace per grid point."""

    grid: Grid
    data: np.ndarray  # object array of StateSpace, shape == grid.shape

    def __getitem__(self, idx) -> StateSpace:
        return self.data[idx]

    def items(self):
        for idx, _ in self.grid.points():
            yield idx, self.data[idx]


def pss_object(obj) -> GriddedSystem:
    if obj.classname != "pss":
        raise TypeError(f"expected pss, got {obj.classname}")
    p = _props(obj)
    grid = rgrid_object(p["DomainPrivate"])
    data = ss_object(p["DataPrivate"])
    if data.shape != grid.shape:
        raise ValueError(f"data {data.shape} does not match grid {grid.shape}")
    return GriddedSystem(grid, data)


def pmat_object(obj) -> tuple[Grid, np.ndarray]:
    p = _props(obj)
    return rgrid_object(p["DomainPrivate"]), np.asarray(p["DataPrivate"], dtype=float)


@lru_cache(maxsize=None)
def _load(names: tuple[str, ...]) -> dict:
    from matio import load_from_mat  # imported lazily so the module imports without mat-io

    if not RESULT_FILE.exists():
        raise FileNotFoundError(RESULT_FILE)
    return load_from_mat(str(RESULT_FILE), variable_names=list(names))


def load(*names: str) -> dict:
    """Raw decoded variables from lpv_design_result.mat."""
    return _load(tuple(sorted(names)))


def scalar(name: str) -> float:
    return float(np.ravel(load(name)[name])[0])


def array(name: str) -> np.ndarray:
    return np.asarray(load(name)[name], dtype=float)


def gridded(name: str) -> GriddedSystem:
    return pss_object(load(name)[name])


def statespace(name: str) -> StateSpace:
    return ss_object(load(name)[name])


def weight(name: str) -> StateSpace:
    return tf_object(load(name)[name])


def lpv_info(loop: str) -> dict:
    """MinGamma and the stage-2 Lyapunov matrices X, Y returned by lpvsyn."""
    info = load(f"info{loop}lpvu")[f"info{loop}lpvu"]
    out = {"MinGamma": float(np.ravel(info["MinGamma"][0, 0])[0])}
    for stage in ("Stage1Info", "Stage2Info"):
        st = info[stage][0, 0]
        out[stage] = {
            "copt": float(np.ravel(st["copt"][0, 0])[0]),
            "X": pmat_object(st["X"][0, 0])[1],
            "Y": pmat_object(st["Y"][0, 0])[1],
        }
    return out


def loop(name: str) -> dict:
    """Everything needed to re-check one designed loop."""
    plant, olic, klpv, khinf, nmeas, ncont = LOOPS[name]
    return {
        "plant": gridded(plant),
        "olic": gridded(olic),
        "K_lpv": gridded(klpv),
        "K_hinf": gridded(khinf),
        "gamma_lpv": scalar(f"gam{name}lpvu"),
        "gamma_hinf": array(f"gam{name}hinf_grid"),
        "nmeas": nmeas,
        "ncont": ncont,
    }


# sysic specifications copied from design/design_*.m (plant name -> generalized plant).
SYSIC = {
    "lon2": dict(
        systemnames="Plon2 Wm Wn Wc Wp Wr Pa Td Da",
        inputvar="[r{1} ; n{3} ; d{1} ; u{1}]",
        outputvar="[Wc ; Wp ; Wr(1)+Td(3) ; Td(1) ; Td(2)]",
        input_to=dict(Plon2="[Pa+Da]", Wm="[Wr]", Wn="[n]", Wc="[u]", Wp="[Wm(1)+Plon2(3)]",
                      Wr="[r]", Pa="[u]", Td="[Plon2+Wn]", Da="[d]"),
    ),
    "lat3": dict(
        systemnames="Plat3 Wm Wn Wc Wp Wr Pa Td Da",
        inputvar="[r{2} ; n{3} ; d{3} ; u{3}]",
        outputvar="[Wc ; Wp ; Wr(1)-Td(1) ; Wr(2)-Td(2) ; Td(3)]",
        input_to=dict(Plat3="[Pa+Da]", Wm="[Wr]", Wn="[n]", Wc="[u]", Wp="[Wm(1)-Plat3(1) ; Wm(2)-Plat3(2)]",
                      Wr="[r]", Pa="[u]", Td="[Plat3+Wn]", Da="[d]"),
    ),
    "lon5": dict(
        systemnames="Plon5 Wm Wn Wc Wp Wr Pa Td Da",
        inputvar="[r{2} ; n{5} ; d{2} ; u{2}]",
        outputvar="[Wc ; Wp ; Wr(1)-Td(1) ; Wr(2)-Td(5) ; Td(2) ; Td(3) ; Td(4)]",
        input_to=dict(Plon5="[Pa+Da]", Wm="[Wr]", Wn="[n]", Wc="[u]", Wp="[Wm(1)-Plon5(1) ; Wm(2)-Plon5(5)]",
                      Wr="[r]", Pa="[u]", Td="[Plon5+Wn]", Da="[d]"),
    ),
    "lat4": dict(
        systemnames="Plat4 Wm Wn Wc Wp Wr Pa Td Da",
        inputvar="[r{2} ; n{4} ; d{3} ; u{3}]",
        outputvar="[Wc ; Wp ; Wr(1)-Td(1) ; Wr(2)-Td(4) ; Td(2) ; Td(3)]",
        input_to=dict(Plat4="[Pa+Da]", Wm="[Wr]", Wn="[n]", Wc="[u]", Wp="[Wm(1)-Plat4(1) ; Wm(2)-Plat4(4)]",
                      Wr="[r]", Pa="[u]", Td="[Plat4+Wn]", Da="[d]"),
    ),
}


def _as_system(value) -> StateSpace:
    if hasattr(value, "classname"):
        return tf_object(value) if value.classname == "tf" else ss_object(value)
    D = np.atleast_2d(np.asarray(value, dtype=float))
    return StateSpace(np.zeros((0, 0)), np.zeros((0, D.shape[1])), np.zeros((D.shape[0], 0)), D)


def design_weights(loop: str) -> dict[str, StateSpace]:
    """Weights, actuator and delay models saved in W<loop> (e.g. Wlat3)."""
    w = load(f"W{loop}")[f"W{loop}"]
    return {name: _as_system(w[name][0, 0]) for name in w.dtype.names}


def generalized_plant(loop: str, plant: StateSpace) -> StateSpace:
    """Rebuild OL<loop> at one grid point from the plant and the saved weights."""
    from .sysic import sysic

    spec = SYSIC[loop]
    systems = design_weights(loop)
    systems[spec["systemnames"].split()[0]] = plant
    return sysic(systems, **spec)
