# Modifications to pyqg in this fork

This fork of [pyqg](https://pyqg.readthedocs.io/en/latest/index.html) (repository `zelk-oss/pyqg`, branch
`modif`) was modified by **Chiara Zelco and Guillaume Lapeyre** in January–February 2026, to run long
forced-dissipative surface quasi-geostrophic (SQG) simulations and save them as xarray/zarr datasets.

This document lists every change with respect to upstream pyqg, the exact formulas implemented, and how the
modified model is used. Everything else in the package is upstream pyqg; please cite pyqg as indicated in
`README.rst`.

## Contents

1. [Baseline and history](#1-baseline-and-history)
2. [Installation](#2-installation)
3. [Changes to the model](#3-changes-to-the-model)
   - 3.1 [Ekman friction disabled](#31-ekman-friction-disabled)
   - 3.2 [New small-scale spectral filter](#32-new-small-scale-spectral-filter)
   - 3.3 [Large-scale hypo-filter](#33-large-scale-hypo-filter)
   - 3.4 [New parameters `nek` and `cphi`](#34-new-parameters-nek-and-cphi)
   - 3.5 [Removed diagnostic `ENSparamspec`](#35-removed-diagnostic-ensparamspec)
4. [Changes to the xarray output](#4-changes-to-the-xarray-output)
5. [Typical use](#5-typical-use)
6. [Caveats](#6-caveats)

## 1. Baseline and history

The fork starts from upstream commit `9abad33` (2025-05-21, "Merge pull request #333 from
cesar-rocha/fix_bt_inversion"). Commits on `modif`:

| Commit | Date | Message | Files |
|---|---|---|---|
| `26761bf` | 2026-01-30 | changed read me | `README.rst` |
| `7255133` | 2026-01-30 | fixed forcing bug, added filtr | `pyqg/kernel.pyx`, `pyqg/model.py` |
| `58466e5` | 2026-02-02 | changed xarray_output file with Lapeyre's suggestions | `pyqg/xarray_output.py` |
| `3b4c3c7` | 2026-02-02 | changes to xarray output file | `pyqg/xarray_output.py` |
| `c8827b4` | 2026-02-09 | final changes to xarray_output | `pyqg/xarray_output.py` |

Commit `7255133` also rewrote the line endings of `kernel.pyx` and `model.py`, so a plain `git diff` shows
~3000 changed lines. The real changes are about 140 lines. To see only them:

```bash
git diff --ignore-cr-at-eol --ignore-space-change 9abad33 modif
```

## 2. Installation

`pyqg/kernel.pyx` is Cython and was modified, so the package must be compiled from this fork, not installed
from PyPI/conda-forge. From the root of this repository:

```bash
pip install -e .
```

Re-run it after every change to `kernel.pyx`. `model.py` and `xarray_output.py` are plain Python.

## 3. Changes to the model

Notation: $\kappa = \sqrt{k^2 + l^2}$ is the modulus of the wavenumber, $n_x$ the number of grid points,
$n_k = n_x/2 + 1$ the number of zonal wavenumbers of the real FFT.

### 3.1 Ekman friction disabled

The linear (Ekman) drag on the lower layer is no longer applied during time stepping. It is switched off in
two places:

- `model.py`, `Model._step_forward`: the call `self._do_friction()` is commented out (`# remove GL`).
- `kernel.pyx`, `PseudoSpectralKernel._do_friction`: the body is replaced by `pass`.

The Cython routine `__do_friction` still exists and was generalised (see 3.4), but nothing calls it. As a
consequence, **`rek` no longer acts as a drag**: in this fork it is the amplitude of the large-scale
hypo-filter (3.3).

> Motivation: _to fill_.

### 3.2 New small-scale spectral filter

Upstream (`Model._initialize_filter`, following Arbic & Flierl 2003) uses the non-dimensional wavenumber
$\kappa^* = \sqrt{(k\,dx)^2 + (l\,dy)^2}$ and

$$F_\text{up}(\kappa^*) = \begin{cases} 1 & \kappa^* \le 0.65\pi \\ \exp\!\left[-\,\text{filterfac}\,(\kappa^* - 0.65\pi)^4\right] & \kappa^* > 0.65\pi \end{cases}$$

The fork uses the dimensional wavenumber $\kappa = \sqrt{k^2 + l^2}$, a user-set cutoff `cphi` and a
sixth-order exponent:

$$F(\kappa) = \begin{cases} 1 & \kappa \le c_\phi \\ \exp\!\left[-\ln\!\left(1 + \dfrac{4\pi}{n_x}\,\text{filterfac}\right) \left(\dfrac{\kappa - c_\phi}{n_k - c_\phi}\right)^{6}\right] & c_\phi < \kappa \le n_k \\ 0 & \kappa > n_k \end{cases}$$

- At the largest retained wavenumber, $\kappa = n_k$, the factor is $F = 1/(1 + 4\pi\,\text{filterfac}/n_x)$.
- Wavenumbers beyond $n_k$ (the corners of the spectral square) are set to zero.
- As in upstream, the filter multiplies $\hat q$ once per time step (`Model._filter`).

> Motivation: _to fill_.

### 3.3 Large-scale hypo-filter

A second filter damps the largest scales. It is multiplied into the same array, so the model applies
`filtr = F * H` at every step:

$$H(\kappa) = \begin{cases} \exp\!\left[-\,\text{rek}\left(\dfrac{\kappa - 5}{1 - 5}\right)^{4}\right] & \kappa \le 5 \\ 1 & \kappa > 5 \end{cases}$$

- $H(5) = 1$, $H(1) = e^{-\text{rek}}$, $H(0) = e^{-\text{rek}\,(5/4)^4}$.
- The cutoff wavenumber 5 is hard-coded.
- Three alternative forms tried during development are left commented out in `_initialize_filter`.

> Motivation: _to fill_ (large-scale energy sink replacing the Ekman drag?).

### 3.4 New parameters `nek` and `cphi`

| Parameter | Default | Where | Meaning |
|---|---|---|---|
| `cphi` | `30.0` (`Model`), `1.0` (kernel init) | `model.py`, `kernel.pyx` | cutoff wavenumber of the filter 3.2 |
| `nek` | `1` | `model.py`, `kernel.pyx` | power of the friction operator: `rek * (k²+l²)**nek` |

`nek` enters:

- `kernel.pyx`, `__do_friction`: `dqhdt += rek * k2l2**nek * ph`, skipping the mode $k = l = 0$. This is
  unused, because friction is disabled (3.1).
- `model.py`, `stability_analysis` (bottom-friction term of the linear operator): `rek * wv2**nek`.

Both `nek` and `cphi` are saved as dataset attributes (section 4).

Other kernel changes:

- `filtr` is allocated in `PseudoSpectralKernel.__init__` and set to 1 in `Model.__init__` before `_initialize_filter` runs.
- A `filtr_hypo` attribute (complex) is declared but not used; `H` is folded into `filtr`.

### 3.5 Removed diagnostic `ENSparamspec`

The diagnostic `ENSparamspec` (spectral contribution of the parameterization to enstrophy) and its function
`_calc_parameterization_enstrophy_spectrum` are removed. The description of `paramspec` loses "to energy".

> Reason: _not recorded_.

## 4. Changes to the xarray output

`pyqg/xarray_output.py` was rewritten (commits `58466e5`, `3b4c3c7`, `c8827b4`, with suggestions from
Guillaume Lapeyre) to store only the real-space fields and write long runs snapshot by snapshot.

### Fields and attributes

| | Upstream | Fork |
|---|---|---|
| Variables | `q, u, v, ufull, vfull, qh, uh, vh, ph, dqhdt, Ubg, Qy` + `p, dqdt` (inverted from spectral) + all diagnostics | `q, u, v` (dims `time, lev, y, x`) + `times` (model time) |
| Coordinates | `time, lev, lev_mid, x, y, l, k` | `time, lev, lev_mid, x, y` |
| Attributes `pyqg:*` | includes `nk, nl, pmodes, radii` | those four removed; `nek, cphi` added |

### `model_to_dataset(m)` (changed)

Returns one snapshot with the `time` coordinate set to `m.t`. Spectral fields and diagnostics are no longer
included.

### `create_dataset_gl(m, nt_total=1)` (new)

Creates an empty dataset for `nt_total` snapshots:

- `q`, `u`, `v` are preallocated as float64 zeros of shape `(nt_total, nz, ny, nx)`;
- `time` is the snapshot index `0 … nt_total−1`, and the model time goes in the variable `times`.

### `model_to_dataset_gl(ds, m, itime=0)` (new)

Copies the current `q`, `u`, `v` and `m.t` of the model into slot `itime` of `ds` and returns `ds`.

### Use

```python
from pyqg import xarray_output as qgio

ds = qgio.create_dataset_gl(m, nT)                  # nT snapshots
ds = qgio.model_to_dataset_gl(ds, m, itime=0)       # initial state
for ix, _ in enumerate(m.run_with_snapshots(tsnapstart=t0, tsnapint=dt_snap), start=1):
    ds = qgio.model_to_dataset_gl(ds, m, itime=ix)
```

## 5. Typical use

Settings of the SQG runs that use this fork (`routine_save_sqg.py`, project `my-pyqg`):

```python
import numpy as np, pyqg
from pyqg import sqg_model

forcing = pyqg.parameterizations.RingForcing(k_in_forc=5, k_out_forc=7, mag_noise_forc=3)
m = sqg_model.SQGModel(
    L=2*np.pi, Nb=1., f_0=1., H=1., U=0., nx=512,
    dt=1e-4, tmax=100, twrite=1000, ntd=4,
    filterfac=10., cphi=31.,   # small-scale filter, 3.2
    rek=1e-3,                  # amplitude of the large-scale hypo-filter, 3.3 (NOT a drag)
    nek=-1,                    # no effect: friction is disabled
    parameterization=forcing,
)
```

The energy input is the upstream `RingForcing`, which adds stochastic forcing on the ring $5 < \kappa \le 7$.
The sinks are the two filters, $F$ at small scales and $H$ at large scales.

## 6. Caveats

- **`rek` changed meaning.** It sets the hypo-filter, not a drag. Code written for upstream pyqg that passes
  a physical drag `rek` gets a different model here.
- **The filters depend on `dt`.** $F$ and $H$ are applied once per step with fixed factors, so the damping
  per unit time scales as $1/dt$. For example, the hypo-filter damps mode $\kappa$ at the rate
  $\text{rek}\,((5-\kappa)/4)^4/dt$. Changing `dt` changes the dissipation unless `filterfac` and `rek` are
  rescaled.
- **The filter assumes $L = 2\pi$.** $\kappa$ is dimensional and is compared with $n_k$, a number of modes.
  The two coincide only when the fundamental wavenumber $2\pi/L$ equals 1.
- **Memory.** `create_dataset_gl` preallocates `3 × nt_total × nx × ny` float64 values. That is about
  11.5 GB for `nx = 512` and 1829 snapshots, per simulation.
- **Forcing noise.** `RingForcing` (upstream) draws from the global `np.random` state. Simulations started as
  forked processes from the same parent get identical noise unless each one is reseeded.
- **Upstream output functions changed.** `model_to_dataset` / `m.to_dataset()` no longer return spectral
  fields or diagnostics.
