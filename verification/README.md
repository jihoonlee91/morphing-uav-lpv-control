# verification/

Checks of the LPV design that run without MATLAB. Results and findings are
in [`docs/VERIFICATION.md`](../docs/VERIFICATION.md).

```bash
python3 -m venv .venv
.venv/bin/pip install -r verification/requirements.txt
.venv/bin/python -m pytest verification -v              # about 15 s
.venv/bin/python verification/scripts/make_figures.py   # writes docs/figures/*.png
octave-cli --no-gui verification/octave/run_tests.m    # needs GNU Octave (apt install octave)
```

| Path | Contents |
|---|---|
| `gtmlpv/data.py` | Reads `data/lpv_design_result.mat` (MATLAB `ss`, `tf`, and LPVTools `pss`/`pmat`/`rgrid` objects, decoded with [mat-io](https://pypi.org/project/mat-io/)) into NumPy |
| `gtmlpv/lti.py` | State-space models, lower LFT, H-infinity norm (Bruinsma-Steinbuch), stability |
| `gtmlpv/sysic.py` | MATLAB `sysic` interconnection, driven by the same strings as `design/design_*.m` |
| `gtmlpv/lpvlmi.py` | The rate-unbounded `lpvsyn` LMIs, with LPVTools' plant balancing and orthogonalization ported |
| `gtmlpv/morph.py` | Morphing mass model (`morphing_effect.m`) and control derivatives from the GTM aero database |
| `tests/` | pytest suite: saved designs, design plants, morphing input column, mass model |
| `octave/` | GNU Octave tests of `morphing_effect.m`, `sas2tas`/`tas2sas`, `layer1atm`, `euler321` |
| `scripts/make_figures.py` | The figures in the README and `docs/` |

Python 3.10 or later.
