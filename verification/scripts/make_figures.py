"""Regenerate the README figures from the saved design (no MATLAB needed).

    python verification/scripts/make_figures.py            # writes docs/figures/*.png

Every number plotted comes from GTM_DesignSim/gtm_design/data/lpv_design_result.mat,
the GTM aero database, or the checks in verification/gtmlpv.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import scipy.linalg as sla  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gtmlpv import data, lti, morph  # noqa: E402

# Reference palette (dataviz skill): categorical slots 1-3, text and grid inks.
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
TEXT, TEXT2, GRID, SURFACE = "#191919", "#666666", "#e6e6e6", "#ffffff"

plt.rcParams.update({
    "font.size": 9,
    "font.family": "DejaVu Sans",
    "axes.edgecolor": "#bdbdbd",
    "axes.labelcolor": TEXT,
    "axes.titlesize": 10,
    "axes.titlecolor": TEXT,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.color": GRID,
    "grid.linewidth": 0.6,
    "xtick.color": TEXT2,
    "ytick.color": TEXT2,
    "legend.frameon": False,
    "legend.labelcolor": TEXT,
    "figure.facecolor": SURFACE,
    "axes.facecolor": SURFACE,
    "savefig.dpi": 200,
    "savefig.bbox": "tight",
    "lines.linewidth": 1.5,
})

LOOP_TITLES = {
    "lon2": "Longitudinal CAS (normal acceleration)",
    "lat3": "Lateral-directional CAS (sideslip, roll rate)",
    "lon5": "Longitudinal autopilot (airspeed, altitude)",
    "lat4": "Lateral-directional autopilot (sideslip, roll angle)",
}


def step_response(sys: lti.StateSpace, t: np.ndarray, u: int = 0) -> np.ndarray:
    """Exact zero-order-hold step response (outputs x time) for input ``u``."""
    n = sys.nstates
    dt = t[1] - t[0]
    M = np.zeros((n + 1, n + 1))
    M[:n, :n] = sys.A
    M[:n, n] = sys.B[:, u]
    E = sla.expm(M * dt)
    Phi, Gam = E[:n, :n], E[:n, n]
    x = np.zeros(n)
    y = np.empty((sys.C.shape[0], t.size))
    for k in range(t.size):
        y[:, k] = sys.C @ x + sys.D[:, u]
        x = Phi @ x + Gam
    return y


def figure_gamma(out: Path) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(9.2, 5.6), sharex=True)
    for ax, name in zip(axes.flat, data.LOOPS):
        L = data.loop(name)
        hinf, lpv = [], []
        for idx, P in L["olic"].items():
            hinf.append(lti.hinfnorm(lti.lft(P, L["K_hinf"][idx], L["nmeas"], L["ncont"]), rtol=1e-5)[0])
            lpv.append(lti.hinfnorm(lti.lft(P, L["K_lpv"][idx], L["nmeas"], L["ncont"]), rtol=1e-5)[0])
        k = np.arange(1, len(lpv) + 1)
        ax.plot(k, lpv, "o", ms=3.5, color=BLUE, label="LPV controller, frozen at the grid point")
        ax.plot(k, hinf, "s", ms=3.5, color=ORANGE, label="Pointwise H$_\\infty$ controller")
        g = L["gamma_lpv"]
        ax.axhline(g, color=TEXT2, lw=1, ls="--")
        ax.annotate(f"LPV bound $\\gamma$ = {g:.3g} (all 63 points, any rate)", (1, g), xytext=(0, 9),
                    textcoords="offset points", color=TEXT2, fontsize=8)
        ax.set_title(LOOP_TITLES[name], loc="left")
        ax.set_ylim(0, 1.35 * g)
        ax.set_ylabel(r"$\|T_{zw}\|_\infty$")
    for ax in axes[-1]:
        ax.set_xlabel("Grid point (airspeed fastest, then altitude, then $\\eta_s$)")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=2, bbox_to_anchor=(0.5, 1.03))
    fig.tight_layout()
    fig.savefig(out / "verification_gamma.png")
    plt.close(fig)


def figure_etaa(out: Path) -> None:
    d = data.load("sch_tas_trim", "sch_alp_trim")
    tas, alpha = data.pss_object(d["sch_tas_trim"]), data.pss_object(d["sch_alp_trim"])
    plat3 = data.gridded("Plat3")
    aero = morph.AeroTables()
    design, physical = [], []
    for idx, (_, alt, eta) in plat3.grid.points():
        cols = morph.lateral_input_columns(alpha[idx].D.item(), tas[idx].D.item(), alt, eta, aero)
        design.append(plat3[idx].B[1, 2])
        physical.append((cols["morph_R"] - cols["morph_L"])[1])
    k = np.arange(1, len(design) + 1)
    fig, ax = plt.subplots(figsize=(8.0, 3.2))
    ax.axhline(0, color="#9e9e9e", lw=0.8)
    ax.plot(k, design, "o", ms=3.5, color=ORANGE, label="Saved design model: (right spoiler - left spoiler)/2")
    ax.plot(k, physical, "s", ms=3.5, color=BLUE, label="Asymmetric span morphing (aero database + mass model)")
    ax.set_xlabel("Grid point (airspeed fastest, then altitude, then $\\eta_s$)")
    ax.set_ylabel(r"$\partial \dot p / \partial \eta_a$  [rad/s$^2$ per %]")
    ax.set_title("Roll-acceleration effectiveness of the asymmetric-morphing input", loc="left", pad=28)
    fig.legend(*ax.get_legend_handles_labels(), loc="upper center", ncol=2, fontsize=8, bbox_to_anchor=(0.5, 0.93))
    fig.tight_layout()
    fig.savefig(out / "etaa_effectiveness.png")
    plt.close(fig)


def figure_cas_steps(out: Path) -> None:
    t = np.linspace(0, 6, 601)
    panels = [
        # (closed-loop name prefix, input, output, label, ideal-model weight name)
        ("lon2", 0, 2, "Normal acceleration $a_n/a_{n,c}$", 0),
        ("lat3", 0, 0, r"Sideslip $\beta/\beta_c$", 0),
        ("lat3", 1, 1, "Roll rate $p/p_c$", 1),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(10.0, 3.2), sharey=True)
    for ax, (loop, u, y, label, m) in zip(axes, panels):
        W = data.design_weights(loop)
        # Command in plotted units; Ps(3,3) = -1/g turns body a_z into a_n [g], so take |.|.
        scale = abs(W["Wr"].D[u, u] * W["Ps"].D[y, y])
        for name, color in ((f"CL{loop}lpvu", BLUE), (f"CL{loop}hinf", ORANGE)):
            CL = data.gridded(name)
            for idx, sys in CL.items():
                ax.plot(t, step_response(sys, t, u)[y] / scale, color=color, lw=0.8, alpha=0.55)
        Wm = W["Wm"]
        ideal = step_response(lti.StateSpace(Wm.A, Wm.B, Wm.C[m:m + 1], Wm.D[m:m + 1]), t, m)[0]
        ax.plot(t, ideal, color=TEXT, lw=1.4, ls="--")
        ax.set_title(label, loc="left")
        ax.set_xlabel("Time [s]")
    axes[0].set_ylabel("Response to a unit step command")
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], color=BLUE, lw=1.5), Line2D([], [], color=ORANGE, lw=1.5),
               Line2D([], [], color=TEXT, lw=1.4, ls="--")]
    fig.legend(handles, ["LPV (frozen at each of the 63 points)", "Pointwise H$_\\infty$", "Ideal model $W_m$"],
               loc="upper center", ncol=3, bbox_to_anchor=(0.5, 1.06))
    fig.tight_layout()
    fig.savefig(out / "cas_step_responses.png")
    plt.close(fig)


def figure_trim(out: Path) -> None:
    d = data.load("sch_tas_trim", "sch_alp_trim", "sch_throttle_trim")
    tas = data.pss_object(d["sch_tas_trim"])
    alpha = data.pss_object(d["sch_alp_trim"])
    thr = data.pss_object(d["sch_throttle_trim"])
    grid = tas.grid
    sas, alts, etas = grid.values
    fig, axes = plt.subplots(2, 3, figsize=(9.6, 5.0), sharex="col", sharey="row")
    colors = (BLUE, ORANGE, AQUA)
    for j, alt in enumerate(alts):
        for k, (eta, color) in enumerate(zip(etas, colors)):
            v = [tas[i, j, k].D.item() for i in range(sas.size)]
            axes[0, j].plot(v, [alpha[i, j, k].D.item() for i in range(sas.size)], "o-", ms=3.5, color=color,
                            label=f"$\\eta_s$ = {eta:g} %")
            axes[1, j].plot(v, [thr[i, j, k].D.item() for i in range(sas.size)], "o-", ms=3.5, color=color)
        axes[0, j].set_title(f"h = {alt:,.0f} ft", loc="left")
        axes[1, j].set_xlabel("True airspeed [kt]")
    axes[0, 0].set_ylabel("Trim angle of attack [deg]")
    axes[1, 0].set_ylabel("Trim throttle [%]")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=3, bbox_to_anchor=(0.5, 1.04))
    fig.tight_layout()
    fig.savefig(out / "trim_conditions.png")
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=data.REPO_ROOT / "docs" / "figures")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for make in (figure_trim, figure_cas_steps, figure_gamma, figure_etaa):
        make(args.out)
        print(f"{make.__name__}: done")


if __name__ == "__main__":
    main()
