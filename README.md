
[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/MarcoKulueke/globagrim_project/HEAD)

# Global Atmospheric Grid Point Model

![logo](https://github.com/MarcoKulueke/globagrim_project/blob/main/png/logo.png?raw=true)

GLOBAGRIM is a simplified global atmospheric circulation model: it solves the
primitive equations on a latitude/longitude grid with sigma vertical
coordinates, stepping surface pressure, wind, and temperature forward in time
from a chosen initial condition. It's meant as a compact, readable
illustration of how a grid-point atmospheric model works, not an
operational forecast model.

It is inspired by GLOBAGIM of CLISAP (more information can be found via: https://www.clisap.de/research/b:-climate-manifestations-and-impacts/crg-dynamical-systems/models/globagim/).

## Installation
Install [uv](https://docs.astral.sh/uv/getting-started/installation/), then from the repository root run:
```bash
uv sync
```
This creates a `.venv` with GLOBAGRIM and all dependencies installed, pinned exactly per `uv.lock`.
Then, run commands inside the environment with `uv run`, e.g.:
```bash
uv run python
```
or activate it directly with:
```bash
source .venv/bin/activate
```
To also install the development/docs extras (`jupyter`, `pytest`, `sphinx`), run `uv sync --extra dev` instead.

---
### Alternative
If you already have `numpy`, `xarray`, `netcdf4`, `zarr`, `matplotlib`, `cartopy`, `numba`, `pip` installed, you could add the GLOBAGRIM package to your current environment by executing:
```bash
pip install git+https://github.com/MarcoKulueke/globagrim_project.git#egg=globagrim
```
---

## Tutorial

New to the model? [tutorial.ipynb](tutorial.ipynb) walks you through running
it, plotting and analysing the output, choosing the grid and time step, and
the seven experiments. Open it with `uv run --extra dev jupyter lab tutorial.ipynb`
(after `uv sync --extra dev`).

## Example Usage

A minimal end-to-end example - run the model, then plot a field from the result:

```python
from globagrim import model

model.run()
model.plot()
```

### Running the model

```python
model.run()
```

All parameters are optional and keyword-only; any you omit keep their
previous value (the first call uses the built-in defaults). `model.run()`
writes its output to `OUT` as it integrates - a NetCDF file by default, or a
[Zarr](https://zarr.dev) store if the path ends in `.zarr`:

- `NJ` Number of west-east circles of longitude
- `NK` Number of north-south circles of latitude
- `NL` Number of vertical levels
- `TF` Total integration time, in hours
- `DT` Integration time step, in seconds, or `"auto"` (the default) to let the model pick a stable time step for the grid - see below
- `IEXP` Experiment number, selecting the initial condition:
  - `1` - low pressure system over the Pacific
  - `2` - flow over an isolated mountain in North America
  - `3` - random wind field (meant to become unstable - see below)
  - `4` - pressure pulse travelling around the globe (like the 2022 Hunga Tonga eruption)
  - `5` - the low pressure system of experiment 1 on a non-rotating Earth
  - `6` - balanced westerly flow (experiment 2 without the mountain; ideally nothing changes)
  - `7` - westerly flow over the Earth's real topography (experiment 6 with mountains - see below)
- `INT` Output interval in hours (`0`, the default, writes every time step; other values are rounded to a whole number of time steps)
- `OUT` Output path, e.g. `"output.nc"` (NetCDF, the default) or `"output.zarr"` (Zarr)
- `LDIFF` Switch on horizontal diffusion of wind and temperature (default `False`)
- `FKD` Diffusion coefficient in m²/s (default `2e5`), used if `LDIFF` is on
- `LFIL` Switch on the Robert-Asselin time filter (default `False`)
- `NTFIL` Hours from the start during which the filter is applied, if `LFIL` is on (`0`, the default, filters the whole run)
- `LSPONGE` Switch on the sponge layer at the model top (default `False`)
- `TSPONGE` Damping time at the top model level in hours (default `3`), used if `LSPONGE` is on
- `SPONGE_BASE` Sigma level where the sponge layer ends (default `0.2`), used if `LSPONGE` is on
- `LFRIC` Switch on surface friction (default `False`)
- `TFRIC` Damping time of the wind at the ground in hours (default `24`), used if `LFRIC` is on
- `FRIC_TOP` Sigma level of the top of the boundary layer (default `0.7`), used if `LFRIC` is on

A misspelled parameter name (e.g. `dt=60` instead of `DT=60`) raises an error
that suggests the right name.

### Choosing the grid and the time step

The grid size is set by `NJ` (points around a circle of latitude) and `NK`
(points from pole to pole); `NJ = 2 * NK` gives square grid cells at the
equator. The grid spacing is `360 / NJ` degrees:

| Grid | `NJ`, `NK` | Spacing | Automatic `DT` |
|---|---|---|---|
| coarse | `72, 36` | 5° | 60 s |
| default | `144, 72` | 2.5° | 15 s |
| fine | `288, 144` | 1.25° | 3 s |

The time step cannot be chosen freely: the model is only stable if the
fastest waves (about 300 m/s) do not cross more than one grid cell per time
step (the *CFL criterion*). The narrowest grid cells are next to the poles,
where the circles of longitude converge, so they set the limit. A finer grid
therefore needs a smaller time step - halving the grid spacing roughly
quarters the time step here, and makes a run about 16 times as expensive.

With the default `DT="auto"`, the model picks a stable time step for the grid
and prints it together with the estimated limit:

```python
model.run(NJ=72, NK=36)            # coarse grid, DT = 60 s chosen automatically
model.run(NJ=72, NK=36, DT=30)     # a smaller time step of your own
```

If you set a `DT` above the estimated limit you get a warning, and if the run
does become unstable it stops with a `ModelInstabilityError` that explains
why. The output up to the last stable step is kept, so you can plot how the
instability started.

A run can also become unstable with a stable time step: by default nothing in
the model damps small-scale disturbances, so they can grow until the run breaks
down. Experiment 3 is set up to show this - its random wind field breaks down
within a few hours of model time (about 2 hours on the default grid, 6 on the
coarse grid), whatever the time step.

### Real topography

Experiment 7 starts from the balanced westerly flow of experiment 6, but puts
the Earth's real mountains in its way:

```python
model.run(NJ=72, NK=36, IEXP=7, TF=48, INT=3)
model.plot(var_name="SE", center=(90, 30))    # the terrain the model sees
```

Without the wind, nothing would happen: the initial surface pressure falls
with the elevation so that air at rest stays at rest. Everything you see is
the flow being deflected by the terrain.

The winds near steep mountains such as the Andes become unrealistically strong
(up to about 90 m/s), because the model has no friction by default and its
uniform temperature makes the air very stable. On the default grid, the run
breaks down after about 3.5 days. For longer runs, switch on friction,
diffusion and the sponge layer (see the next section): they calm the winds
down, and the model then runs for at least five days:

```python
model.run(IEXP=7, TF=120, INT=6, LDIFF=True, LSPONGE=True, LFRIC=True)
```

The elevation data (`globagrim/data/topography.nc`) has a resolution of 2.5°,
so grids finer than the default get smoother slopes, but no additional
mountains. It is derived from the surface height of the NCEP-NCAR Reanalysis 1,
provided by the NOAA Physical Sciences Laboratory, Boulder, Colorado, USA
(<https://psl.noaa.gov>), with values below sea level set to 0.

### Diffusion, time filter, sponge layer and surface friction

Four optional switches - all off by default, so you can compare runs with and
without them. Three of them damp numerical noise:

- **Horizontal diffusion** (`LDIFF=True`) smooths wind and temperature with a
  strength set by `FKD` (in m²/s). The default `FKD=2e5` is gentle - it damps
  the shortest waves on a 5° grid over about two days. Stronger diffusion damps
  noise faster but also smooths the real flow, and it lowers the largest stable
  time step on fine grids (`DT="auto"` takes that into account):

  ```python
  model.run(NJ=72, NK=36, IEXP=3, TF=24)                         # breaks down after about 6 hours
  model.run(NJ=72, NK=36, IEXP=3, TF=24, LDIFF=True, FKD=1e7)    # noise is smoothed away
  ```

- **Robert-Asselin time filter** (`LFIL=True`) damps the leapfrog scheme's
  spurious *computational mode*, in which even and odd time steps drift apart.
  `NTFIL` limits it to the first hours of a run (`0` = whole run).

- **Sponge layer** (`LSPONGE=True`) absorbs waves at the model top. The model
  ends at its top level as if there were a lid, so waves travelling upwards -
  like the gravity waves of air flowing over a mountain - are reflected back
  down there and pile up. The sponge layer damps the deviations of wind and
  temperature from their zonal mean (the average around each circle of
  latitude) in the levels above `SPONGE_BASE` (default `0.2`, the top fifth of
  the atmosphere's mass), most strongly at the top, where they decay within
  `TSPONGE` hours (default `3`). The damping fades out gradually downwards,
  because a sudden edge would itself reflect waves. A zonally uniform flow,
  like experiment 6, is not affected.

  In experiment 2 the waves from the mountain reach the model top; with the
  sponge layer the north-south wind they cause at the top level is about five
  times weaker:

  ```python
  model.run(NJ=72, NK=36, IEXP=2, TF=48, OUT="no_sponge.nc")
  model.run(NJ=72, NK=36, IEXP=2, TF=48, LSPONGE=True, OUT="sponge.nc")
  ```

The fourth, **surface friction** (`LFRIC=True`), is physics rather than
noise control: near the ground, the wind is slowed by the rough surface. The
model represents this, as in the Held-Suarez benchmark for dry atmosphere
models, by a drag that slows the wind in the boundary layer below `FRIC_TOP`
(default `0.7`, the lowest 30 % of the atmosphere's mass). It is strongest at
the ground, where it would stop the wind within about `TFRIC` hours (default
`24`) if nothing drove it, and weakens linearly upwards. In experiment 2 it
slows the mean wind near the ground from about 13 to 9 m/s within two days.
It also changes a perfectly balanced flow: with friction, experiment 6 no
longer stays steady - the slowed air near the ground drifts towards low
pressure and slowly redistributes mass.

### Visualizing the results

```python
model.plot()
```

Reads back the NetCDF file or Zarr store written by the preceding `model.run()` call and
renders one field as a map, so `model.run()` must be called at least once
before `model.plot()`. All parameters are optional:

- `var_name` Field to plot - one of:
  - `SE` Surface elevation (orography)
  - `PSG` Sea level pressure
  - `T` Temperature
  - `U` Zonal (east-west) wind
  - `V` Meridional (north-south) wind
- `out_step` Output time step to plot (index into the output's `time` dimension)
- `center` Tuple `(<lon>, <lat>)`, map projection center
- `min_max` Tuple `(<min>, <max>)` fixed colorbar range; omit for an automatic range
- `save` Path to save the figure to (e.g. `"test.png"`); omit to display it interactively instead

## Development

Run the test suite with:
```bash
uv run pytest
```

Build the documentation with:
```bash
cd docs && uv run make html
```

[Binder](https://mybinder.org) cannot read `uv.lock`, so it installs from
`requirements.txt` (with the Python version from `runtime.txt`) instead. That
file is generated from `uv.lock` - regenerate it whenever you change the
dependencies:
```bash
uv export --format requirements-txt --extra dev --no-hashes -o requirements.txt
```

## License

MIT - see [LICENSE.md](LICENSE.md).
