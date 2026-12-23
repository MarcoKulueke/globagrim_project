# Changelog

## Unreleased

- **Experiment 7: flow over the Earth's real topography** - the balanced
  westerly flow of experiment 6 with real mountains in its way. The elevation
  data (2.5 degrees, from the NCEP-NCAR Reanalysis 1 of NOAA PSL) is part of
  the package.
- **More accurate pressure gradient force over mountains**: it is now computed
  from the logarithm of the surface pressure, so that it cancels the terrain
  slope exactly for a uniform temperature. Before, air at rest over the real
  topography reached 98 m/s within 6 hours; now it stays at rest. Experiment 2
  changes noticeably (surface pressure by up to 3 hPa after 24 hours on the
  coarse grid), the experiments without mountains by less than 0.02 hPa.

## 1.1.0

- **Fixed the vertical mass budget** - three index errors left over from the
  original Fortran code (levels 1..NL) in the trend calculation:
  - the vertical sum of the mass divergence left out the top model level, so
    air could flow into or out of it without changing the surface pressure or
    the vertical motion;
  - the vertical advection left out the lowest model level;
  - the adiabatic heating of the top level used the values of the level below.

  The model's results change slightly (experiment 1 by a few tenths of a
  hPa); the experiments are much more robust: experiment 2 (flow over a
  mountain), which used to break down after about 16 hours, now runs for at
  least five days. Experiment 3 still breaks down as intended, but later
  (about 6 hours on the coarse grid instead of 1).
- **Sponge layer at the model top** (`LSPONGE`, off by default; `TSPONGE`,
  `SPONGE_BASE`): damps the deviations of wind and temperature from their
  zonal mean in the top levels, so upward-travelling waves are absorbed
  instead of being reflected at the model top.
- **Surface friction** (`LFRIC`, off by default; `TFRIC`, `FRIC_TOP`): a
  Held-Suarez-type drag that slows the wind in the boundary layer near the
  ground.

## 1.0.0

The first stable version.

### Running the model
- **Much faster:** the trend calculation, boundary conditions, time stepping
  and output writing are compiled and parallelized with Numba. A 1-hour run on
  the default 144 x 72 grid takes about 1 s instead of about 5 minutes.
  Compiled code is cached on disk, and the number of threads is limited to the
  CPUs the process may use (e.g. in Binder or JupyterHub containers).
- **Automatic time step:** `DT="auto"` (the default) picks a stable time step
  for the grid. A `DT` above the estimated stability limit gives a warning.
- **Clear errors:** an unstable run stops with a `ModelInstabilityError` that
  explains the likely cause, and keeps the output up to the last stable step.
  Misspelled or invalid parameters raise an error that suggests the right one.
- **Zarr output:** an output path ending in `.zarr` writes a Zarr store
  instead of a NetCDF file.
- `INT` is rounded to a whole number of time steps and keeps its value
  between runs; progress messages show the steps, model time and outputs
  written.
- Several `model.run()` calls in one session, and `model.plot()` after a run,
  now work reliably.

### Physics and experiments
- Optional horizontal diffusion (`LDIFF`, `FKD`) and Robert-Asselin time
  filter (`LFIL`, `NTFIL`); both off by default.
- New experiments: 4 (pressure pulse travelling around the globe, like the
  2022 Hunga Tonga eruption), 5 (the low pressure system of experiment 1 on a
  non-rotating Earth) and 6 (balanced westerly flow).
- Two silent errors in the trend calculation were fixed.

### Documentation and setup
- New tutorial notebook (`tutorial.ipynb`) and a short intro presentation.
- The README explains how to choose the grid and time step, the experiments,
  and the diffusion and filter switches.
- The environment is managed with [uv](https://docs.astral.sh/uv/)
  (`pyproject.toml`, `uv.lock`) instead of conda; Binder installs from the
  generated `requirements.txt`.
- Regression tests for the model, the output and the parameter checks.

### Known limitations
- Experiment 2 (flow over a mountain) breaks down after about 16 model hours,
  starting at the top model level - the model has no damping layer at its
  upper boundary yet. (Fixed in 1.1.0: the actual cause was an error in the
  vertical mass budget, not the missing damping layer.)
