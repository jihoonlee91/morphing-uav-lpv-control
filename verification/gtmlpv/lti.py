"""Small, dependency-light LTI toolkit used to re-check the saved designs.

Everything here is written from the textbook definitions so the checks do not
depend on MATLAB, the Control System Toolbox, or LPVTools:

* ``lft``      -- lower linear fractional transformation F_l(P, K)
* ``hinfnorm`` -- H-infinity norm via the Bruinsma--Steinbuch two-step
                  algorithm (Hamiltonian imaginary-axis eigenvalues)
* ``hinf_below`` -- certificate that ||G||_inf < gamma (Hamiltonian test)
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.linalg as sla


@dataclass(frozen=True)
class StateSpace:
    """Continuous-time state-space model x' = Ax + Bu, y = Cx + Du."""

    A: np.ndarray
    B: np.ndarray
    C: np.ndarray
    D: np.ndarray

    def __post_init__(self) -> None:
        A = np.asarray(self.A, dtype=float)
        B = np.asarray(self.B, dtype=float)
        C = np.asarray(self.C, dtype=float)
        D = np.atleast_2d(np.asarray(self.D, dtype=float))
        n = A.shape[0] if A.ndim == 2 else 0
        A = A.reshape(n, n)
        B = B.reshape(n, -1) if n else B.reshape(0, D.shape[1])
        C = C.reshape(-1, n) if n else C.reshape(D.shape[0], 0)
        if D.size == 1 and D.shape != (C.shape[0], B.shape[1]):
            D = np.full((C.shape[0], B.shape[1]), D.item())  # MATLAB scalar-D expansion
        if B.shape[1] != D.shape[1] or C.shape[0] != D.shape[0]:
            raise ValueError(f"inconsistent dimensions: B{B.shape} C{C.shape} D{D.shape}")
        for name, m in zip("ABCD", (A, B, C, D)):
            object.__setattr__(self, name, m)

    @property
    def nstates(self) -> int:
        return self.A.shape[0]

    @property
    def shape(self) -> tuple[int, int]:
        """(outputs, inputs), as MATLAB's size(sys)."""
        return self.D.shape

    def poles(self) -> np.ndarray:
        return np.linalg.eigvals(self.A) if self.nstates else np.zeros(0)

    def is_stable(self, margin: float = 0.0) -> bool:
        """True if every pole has real part < -margin."""
        return bool(np.all(self.poles().real < -margin))

    def freqresp(self, w: np.ndarray) -> np.ndarray:
        """Frequency response G(jw) for each w; returns array (len(w), ny, nu)."""
        w = np.atleast_1d(w)
        n = self.nstates
        out = np.empty((w.size, *self.D.shape), dtype=complex)
        if n == 0:
            out[:] = self.D
            return out
        # Hessenberg form keeps the solves cheap and well conditioned.
        H, Q = sla.hessenberg(self.A, calc_q=True)
        Bq = Q.T @ self.B
        Cq = self.C @ Q
        eye = np.eye(n)
        for k, wk in enumerate(w):
            out[k] = Cq @ np.linalg.solve(1j * wk * eye - H, Bq) + self.D
        return out

    def sigma_max(self, w: np.ndarray) -> np.ndarray:
        return np.array([np.linalg.norm(G, 2) for G in self.freqresp(w)])


def lft(P: StateSpace, K: StateSpace, nmeas: int, ncont: int) -> StateSpace:
    """Lower LFT F_l(P, K): the last ``nmeas`` outputs of P drive K, whose
    ``ncont`` outputs feed the last ``ncont`` inputs of P (MATLAB ``lft(P,K)``)."""
    nz = P.D.shape[0] - nmeas
    nw = P.D.shape[1] - ncont
    A, B1, B2 = P.A, P.B[:, :nw], P.B[:, nw:]
    C1, C2 = P.C[:nz, :], P.C[nz:, :]
    D11, D12 = P.D[:nz, :nw], P.D[:nz, nw:]
    D21, D22 = P.D[nz:, :nw], P.D[nz:, nw:]
    Ak, Bk, Ck, Dk = K.A, K.B, K.C, K.D
    if K.D.shape != (ncont, nmeas):
        raise ValueError(f"controller is {K.D.shape}, expected {(ncont, nmeas)}")
    # Well-posedness: (I - D22 Dk) must be invertible.
    M = np.eye(nmeas) - D22 @ Dk
    Mi = np.linalg.inv(M)
    Ni = np.linalg.inv(np.eye(ncont) - Dk @ D22)
    Acl = np.block([
        [A + B2 @ Ni @ Dk @ C2, B2 @ Ni @ Ck],
        [Bk @ Mi @ C2, Ak + Bk @ Mi @ D22 @ Ck],
    ])
    Bcl = np.vstack([B1 + B2 @ Ni @ Dk @ D21, Bk @ Mi @ D21])
    Ccl = np.hstack([C1 + D12 @ Ni @ Dk @ C2, D12 @ Ni @ Ck])
    Dcl = D11 + D12 @ Ni @ Dk @ D21
    return StateSpace(Acl, Bcl, Ccl, Dcl)


def _hamiltonian(sys: StateSpace, gamma: float) -> np.ndarray:
    A, B, C, D = sys.A, sys.B, sys.C, sys.D
    R = gamma**2 * np.eye(D.shape[1]) - D.T @ D
    Ri = np.linalg.inv(R)
    S = np.eye(D.shape[0]) + D @ Ri @ D.T
    Ah = A + B @ Ri @ D.T @ C
    return np.block([[Ah, B @ Ri @ B.T], [-C.T @ S @ C, -Ah.T]])


def _imag_axis_freqs(sys: StateSpace, gamma: float, tol: float) -> np.ndarray:
    lam = np.linalg.eigvals(_hamiltonian(sys, gamma))
    scale = np.maximum(1.0, np.abs(lam))
    on_axis = np.abs(lam.real) < tol * scale
    w = np.sort(np.abs(lam[on_axis].imag))
    return w


def hinfnorm(sys: StateSpace, rtol: float = 1e-6, max_iter: int = 60) -> tuple[float, float]:
    """H-infinity norm of a stable model and the frequency (rad/s) where it peaks.

    Bruinsma & Steinbuch (1990), "A fast algorithm to compute the H-infinity
    norm of a transfer function matrix", Systems & Control Letters 14:287-293.
    """
    if not sys.is_stable():
        return np.inf, np.nan
    if sys.nstates == 0:
        return float(np.linalg.norm(sys.D, 2)), 0.0
    p = sys.poles()
    # Initial lower bound: DC, high frequency, and the resonant frequencies of the poles.
    cand = [0.0]
    for lam in p:
        r = abs(lam)
        if lam.imag != 0 and r > 0:
            cand.append(r * np.sqrt(max(1e-12, 1 - 2 * (lam.real / r) ** 2)))
        else:
            cand.append(r)
    cand = np.unique(np.asarray(cand))
    sig = sys.sigma_max(cand)
    k = int(np.argmax(sig))
    glb, wpk = float(sig[k]), float(cand[k])
    glb = max(glb, float(np.linalg.norm(sys.D, 2)))
    for _ in range(max_iter):
        gamma = (1 + 2 * rtol) * glb
        w = _imag_axis_freqs(sys, gamma, tol=1e-8)
        if w.size < 2:
            return gamma, wpk
        mids = 0.5 * (w[:-1] + w[1:])
        sig = sys.sigma_max(mids)
        k = int(np.argmax(sig))
        if sig[k] <= glb:
            return gamma, wpk
        glb, wpk = float(sig[k]), float(mids[k])
    return (1 + 2 * rtol) * glb, wpk


def hinf_below(sys: StateSpace, gamma: float) -> bool:
    """Certificate that ||sys||_inf < gamma for a stable model (no Hamiltonian
    eigenvalue on the imaginary axis and gamma > sigma_max(D))."""
    if not sys.is_stable():
        return False
    if np.linalg.norm(sys.D, 2) >= gamma:
        return False
    if sys.nstates == 0:
        return True
    return _imag_axis_freqs(sys, gamma, tol=1e-8).size == 0


def tf_to_ss(num: np.ndarray, den: np.ndarray) -> StateSpace:
    """Controllable-canonical realization of a proper SISO transfer function."""
    num = np.trim_zeros(np.atleast_1d(np.asarray(num, dtype=float)), "f")
    den = np.trim_zeros(np.atleast_1d(np.asarray(den, dtype=float)), "f")
    if num.size == 0:
        return StateSpace(np.zeros((0, 0)), np.zeros((0, 1)), np.zeros((1, 0)), np.zeros((1, 1)))
    if num.size > den.size:
        raise ValueError("improper transfer function")
    num = num / den[0]
    den = den / den[0]
    n = den.size - 1
    num = np.concatenate([np.zeros(n + 1 - num.size), num])
    d = num[0]
    if n == 0:
        return StateSpace(np.zeros((0, 0)), np.zeros((0, 1)), np.zeros((1, 0)), np.array([[d]]))
    A = np.zeros((n, n))
    A[0, :] = -den[1:]
    A[1:, :-1] = np.eye(n - 1)
    B = np.zeros((n, 1))
    B[0, 0] = 1.0
    C = (num[1:] - d * den[1:]).reshape(1, n)
    return StateSpace(A, B, C, np.array([[d]]))


def append(*systems: StateSpace) -> StateSpace:
    """Block-diagonal concatenation (MATLAB ``append`` / ``blkdiag``)."""
    A = sla.block_diag(*[s.A for s in systems])
    B = sla.block_diag(*[s.B for s in systems])
    C = sla.block_diag(*[s.C for s in systems])
    D = sla.block_diag(*[s.D for s in systems])
    return StateSpace(A, B, C, D)
