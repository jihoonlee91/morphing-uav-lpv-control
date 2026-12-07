"""Re-check the LPV synthesis certificate stored by LPVTools ``lpvsyn``.

For a rate-unbounded design (all ``IVRateBounds`` = [-inf, inf]) ``lpvsyn``
searches for *constant* matrices X, Y and 1/gamma such that, at every grid
point, the Becker--Packard LMIs hold on a balanced and orthogonalized copy
of the generalized plant (LPVTools v1.0, ``@pss/lpvsyn.m``, lines 180-300):

    [Ahat X + X Ahat' - B2 B2'   X C11'      Bhat/g    ]
    [C11 X                       -I          D111./g   ]  < 0
    [Bhat'/g                     D111.'/g    -I        ]

    [Y Atil + Atil' Y - C2' C2   Y B11       Ctil'/g   ]
    [B11' Y                      -I          D11.1'/g  ]  < 0
    [Ctil/g                      D11.1/g     -I        ]

    [X    I/g]
    [I/g  Y  ]  > 0

with Ahat = A - B2 C12, Bhat = B1 - B2 D112., Atil = A - B12 C2,
Ctil = C1 - D11.2 C2. Feasibility at all grid points is the LPV analogue of
the H-infinity Riccati conditions and certifies an induced L2 gain below
gamma for *arbitrarily fast* parameter variation over the grid.

This module ports the two plant transformations LPVTools applies first
(``@pmat/lpvbalance.m`` and ``@pss/private/orthog4syn.m``) so the stored X, Y
can be checked directly, without the LMI solver that produced them.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .lti import StateSpace

_EPS = np.finfo(float).eps


def lpvbalance_scalings(packed: list[np.ndarray], blk: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Port of LPVTools ``@pmat/lpvbalance`` (generalized Osborne iteration).

    ``packed`` holds the matrices M_k = [A B; C D] at every grid point and
    ``blk`` the K-by-2 block structure [cols rows]. Returns the row scaling
    vector ``dr`` and inverse column scaling vector ``dci`` so that the
    balanced matrix is ``diag(dr) @ M @ diag(dci)``.
    """
    blk = np.asarray(blk, dtype=int)
    nrows, ncols = packed[0].shape
    nblk = blk.shape[0]
    if blk[:, 0].sum() != ncols or blk[:, 1].sum() != nrows:
        raise ValueError("block structure does not match the matrix size")

    sr = np.zeros((nblk, nrows))
    sc = np.zeros((ncols, nblk))
    full = []  # (block index, row indices, col indices) of non-scalar blocks
    rptr = cptr = 0
    for i, (cdim, rdim) in enumerate(blk):
        rows = np.arange(rptr, rptr + rdim)
        cols = np.arange(cptr, cptr + cdim)
        rptr += rdim
        cptr += cdim
        if rdim > 1 or cdim > 1:
            full.append((i, rows, cols))
        sr[i, rows] = 1.0
        sc[cols, i] = 1.0

    A = np.full((nblk, nblk), -np.inf)
    for Mk in packed:
        Ak = sr @ (np.abs(Mk) ** 2) @ sc
        for ir, rows, _ in full:
            for ic, _, cols in full:
                Ak[ir, ic] = np.linalg.norm(Mk[np.ix_(rows, cols)], 2) ** 2
        A = np.maximum(A, Ak)
    A = A - np.diag(np.diag(A))

    maxiter, reltol = 30, 1e-4
    d = np.ones(nblk)
    cost = A.sum()
    oldcost = max(2 * cost, 10 * _EPS)
    itcnt = 0
    Astart = A.copy()
    while itcnt < maxiter and reltol * oldcost < (oldcost - cost):
        sa = np.maximum(A.sum(axis=0), 10 * _EPS)  # column sums (MATLAB sum(A))
        sat = np.maximum(A.sum(axis=1), 10 * _EPS)  # row sums
        d = d * np.sqrt(np.sqrt(sa / sat))
        d = np.minimum(np.maximum(d, 1e-8), 1e8)
        A = Astart * np.outer(d, 1.0 / d)
        itcnt += 1
        oldcost = max(cost, 10 * _EPS)
        cost = A.sum()
        if d.max() / max(d.min(), 10 * _EPS) > 1e10:
            itcnt = maxiter
    d = np.sqrt(d / d[-1])
    dr = sr.T @ d  # scaling of each row
    dci = sc @ (1.0 / d)  # inverse scaling of each column
    return dr, dci


def orthog4syn(P: StateSpace, nmeas: int, ncont: int) -> StateSpace:
    """Port of LPVTools ``orthog4syn``: unitary/invertible I/O changes that make
    D12 = [0; I] and D21 = [0 I] (the norm from w to z is unchanged)."""
    nd = P.D.shape[1] - ncont
    ne = P.D.shape[0] - nmeas
    a = P.A
    b1, b2 = P.B[:, :nd], P.B[:, nd:]
    c1, c2 = P.C[:ne, :], P.C[ne:, :]
    d11, d12 = P.D[:ne, :nd], P.D[:ne, nd:]
    d21 = P.D[ne:, :nd]
    q12, r12 = np.linalg.qr(d12, mode="complete")
    if np.linalg.matrix_rank(r12) != ncont:
        raise ValueError("D12 does not have full column rank")
    q12 = q12[:, list(range(ncont, ne)) + list(range(ncont))]
    tright = np.linalg.inv(r12[:ncont, :])
    unil = q12.T
    q21, r21 = np.linalg.qr(d21.T, mode="complete")
    if np.linalg.matrix_rank(r21) != nmeas:
        raise ValueError("D21 does not have full row rank")
    unir = q21[:, list(range(nmeas, nd)) + list(range(nmeas))]
    tleft = np.linalg.inv(r21[:nmeas, :])
    c1 = unil @ c1
    c2 = tleft.T @ c2
    b1 = b1 @ unir
    b2 = b2 @ tright
    d11 = unil @ d11 @ unir
    d12 = np.vstack([np.zeros((ne - ncont, ncont)), np.eye(ncont)])
    d21 = np.hstack([np.zeros((nmeas, nd - nmeas)), np.eye(nmeas)])
    d22 = np.zeros((nmeas, ncont))
    return StateSpace(a, np.hstack([b1, b2]), np.vstack([c1, c2]), np.block([[d11, d12], [d21, d22]]))


def lpvsyn_plants(models: list[StateSpace], nmeas: int, ncont: int) -> list[StateSpace]:
    """Balanced and orthogonalized generalized plants, exactly as ``lpvsyn`` builds them."""
    nx = models[0].nstates
    ne = models[0].D.shape[0] - nmeas
    nd = models[0].D.shape[1] - ncont
    packed = [np.block([[m.A, m.B], [m.C, m.D]]) for m in models]
    blk = np.vstack([np.ones((nx, 2), dtype=int), [[nd, ne], [ncont, nmeas]]])
    dr, dci = lpvbalance_scalings(packed, blk)
    out = []
    for Mk in packed:
        Mb = Mk * np.outer(dr, dci)
        bal = StateSpace(Mb[:nx, :nx], Mb[:nx, nx:], Mb[nx:, :nx], Mb[nx:, nx:])
        out.append(orthog4syn(bal, nmeas, ncont))
    return out


@dataclass(frozen=True)
class LmiMargins:
    """Largest eigenvalue of each Riccati LMI (must be < 0) and smallest
    eigenvalue of the coupling LMI (must be > 0), over all grid points."""

    x_lmi: float
    y_lmi: float
    coupling: float

    @property
    def feasible(self) -> bool:
        return self.x_lmi < 0 and self.y_lmi < 0 and self.coupling > 0


def check_lmis(plants: list[StateSpace], X: np.ndarray, Y: np.ndarray, gamma: float,
               nmeas: int, ncont: int) -> LmiMargins:
    """Evaluate the rate-unbounded ``lpvsyn`` LMIs for constant X, Y and gamma."""
    g = 1.0 / gamma
    X = 0.5 * (X + X.T)
    Y = 0.5 * (Y + Y.T)
    nx = X.shape[0]
    xmax = ymax = -np.inf
    for p in plants:
        ne = p.D.shape[0] - nmeas
        nd = p.D.shape[1] - ncont
        ne1, nd1 = ne - ncont, nd - nmeas
        a = p.A
        b1, b2 = p.B[:, :nd], p.B[:, nd:]
        b11, b12 = b1[:, :nd1], b1[:, nd1:]
        c1, c2 = p.C[:ne, :], p.C[ne:, :]
        c11, c12 = c1[:ne1, :], c1[ne1:, :]
        d11 = p.D[:ne, :nd]
        d111dot, d112dot = d11[:ne1, :], d11[ne1:, :]
        d11dot1, d11dot2 = d11[:, :nd1], d11[:, nd1:]
        Ahat = a - b2 @ c12
        Bhat = b1 - b2 @ d112dot
        Atil = a - b12 @ c2
        Ctil = c1 - d11dot2 @ c2
        LX = np.block([
            [Ahat @ X + X @ Ahat.T - b2 @ b2.T, X @ c11.T, g * Bhat],
            [c11 @ X, -np.eye(ne1), g * d111dot],
            [g * Bhat.T, g * d111dot.T, -np.eye(nd)],
        ])
        LY = np.block([
            [Y @ Atil + Atil.T @ Y - c2.T @ c2, Y @ b11, g * Ctil.T],
            [b11.T @ Y, -np.eye(nd1), g * d11dot1.T],
            [g * Ctil, g * d11dot1, -np.eye(ne)],
        ])
        xmax = max(xmax, np.linalg.eigvalsh(0.5 * (LX + LX.T)).max())
        ymax = max(ymax, np.linalg.eigvalsh(0.5 * (LY + LY.T)).max())
    C = np.block([[X, g * np.eye(nx)], [g * np.eye(nx), Y]])
    cmin = np.linalg.eigvalsh(0.5 * (C + C.T)).min()
    return LmiMargins(float(xmax), float(ymax), float(cmin))
