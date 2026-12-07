"""A small re-implementation of MATLAB's ``sysic`` interconnection.

It reads the same strings the design scripts use, for example::

    systemnames = 'Plat3 Wm Wn Wc Wp Wr Pa Td Da'
    inputvar    = '[r{2} ; n{3} ; d{3} ; u{3}]'
    outputvar   = '[Wc ; Wp ; Wr(1)-Td(1) ; Wr(2)-Td(2) ; Td(3)]'
    input_to_Wp = '[Wm(1)-Plat3(1) ; Wm(2)-Plat3(2)]'

so a generalized plant can be rebuilt from its parts and checked against the
saved ``OL*`` models, or rebuilt with a modified plant.
"""

from __future__ import annotations

import re

import numpy as np
import scipy.linalg as sla

from .lti import StateSpace

_TERM = re.compile(r"([+-]?)\s*([A-Za-z_]\w*)\s*(?:\(\s*(\d+)\s*(?::\s*(\d+)\s*)?\))?")


def _signals(expr: str, sizes: dict[str, int]) -> list[tuple[str, int, float]]:
    """Parse '[a ; b(2) ; c-d(1:2)]' into rows of (name, index, sign) sums."""
    body = expr.strip()
    if body.startswith("["):
        body = body[1:-1]
    rows: list[list[tuple[str, int, float]]] = []
    for part in body.split(";"):
        part = part.strip()
        if not part:
            continue
        terms = []
        pos = 0
        while pos < len(part):
            m = _TERM.match(part, pos)
            if not m or m.end() == pos:
                raise ValueError(f"cannot parse {part!r}")
            sign = -1.0 if m.group(1) == "-" else 1.0
            name = m.group(2)
            if m.group(3) is None:
                idx = list(range(sizes[name]))
            else:
                lo = int(m.group(3)) - 1
                hi = int(m.group(4)) if m.group(4) else lo + 1
                idx = list(range(lo, hi))
            terms.append((name, idx, sign))
            pos = m.end()
            while pos < len(part) and part[pos] == " ":
                pos += 1
        width = len(terms[0][1])
        if any(len(t[1]) != width for t in terms):
            raise ValueError(f"size mismatch in {part!r}")
        for k in range(width):
            rows.append([(name, idx[k], sign) for name, idx, sign in terms])
    return rows


def sysic(systems: dict[str, StateSpace], systemnames: str, inputvar: str, outputvar: str,
          input_to: dict[str, str]) -> StateSpace:
    """Interconnect ``systems`` exactly as MATLAB ``sysic`` would."""
    names = systemnames.split()
    # External inputs, e.g. '[r{2} ; n{3}]'
    ext = []
    for part in inputvar.strip()[1:-1].split(";"):
        m = re.fullmatch(r"\s*(\w+)\s*(?:\{\s*(\d+)\s*\})?\s*", part)
        ext.append((m.group(1), int(m.group(2) or 1)))
    sizes = {name: systems[name].D.shape[0] for name in names}  # outputs of each system
    sizes.update({name: n for name, n in ext})

    # Offsets of every system output and external input in the signal vector s = [y_all; w].
    offset, k = {}, 0
    for name in names:
        offset[name] = k
        k += sizes[name]
    ny_all = k
    for name, n in ext:
        offset[name] = k
        k += n
    nsig = k

    def rows_to_matrix(rows):
        M = np.zeros((len(rows), nsig))
        for i, row in enumerate(rows):
            for name, idx, sign in row:
                M[i, offset[name] + idx] += sign
        return M

    blk = [systems[n] for n in names]
    A = sla.block_diag(*[s.A for s in blk])
    B = sla.block_diag(*[s.B for s in blk])
    C = sla.block_diag(*[s.C for s in blk])
    D = sla.block_diag(*[s.D for s in blk])
    # u_all = H s, with s = [y_all; w]
    H = np.vstack([rows_to_matrix(_signals(input_to[n], sizes)) for n in names])
    if H.shape[0] != D.shape[1]:
        raise ValueError("input_to_* sizes do not match the systems' inputs")
    Hy, Hw = H[:, :ny_all], H[:, ny_all:]
    # y_all = C x + D u_all = C x + D (Hy y_all + Hw w)  ->  y_all = E (C x + D Hw w)
    E = np.linalg.inv(np.eye(ny_all) - D @ Hy)
    Cy = E @ C
    Dy = E @ D @ Hw
    Bu = B @ (Hy @ Cy)
    Acl = A + Bu
    Bcl = B @ (Hy @ Dy + Hw)
    O = rows_to_matrix(_signals(outputvar, sizes))
    Oy, Ow = O[:, :ny_all], O[:, ny_all:]
    Ccl = Oy @ Cy
    Dcl = Oy @ Dy + Ow
    return StateSpace(Acl, Bcl, Ccl, Dcl)
