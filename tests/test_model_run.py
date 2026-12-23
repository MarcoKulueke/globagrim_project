from netCDF4 import Dataset

from globagrim import model


def test_run_recomputes_time_steps_each_call(tmp_path):
    # Regression test: a second model.run() call used to silently reuse the
    # first call's timestep count because it was cached at module import
    # time instead of recomputed from the current TF/DT.
    out1 = tmp_path / "run1.nc"
    out2 = tmp_path / "run2.nc"

    model.run(NJ=18, NK=9, TF=0.025, DT=15.0, OUT=str(out1))
    model.run(NJ=18, NK=9, TF=0.1, DT=15.0, OUT=str(out2))

    with Dataset(out1) as ds1, Dataset(out2) as ds2:
        n1 = ds1.dimensions["time"].size
        n2 = ds2.dimensions["time"].size

    assert n2 > n1


def test_run_handles_grid_size_change_across_runs(tmp_path):
    # Regression test: calling model.run() with a different grid size than
    # a previous call in the same session used to crash with a
    # "could not broadcast" ValueError, because state arrays were sized
    # once at first import rather than rebuilt per run.
    model.run(NJ=18, NK=9, TF=0.0, OUT=str(tmp_path / "small.nc"))
    model.run(NJ=36, NK=18, TF=0.0, OUT=str(tmp_path / "big.nc"))


def test_plot_does_not_raise(tmp_path):
    # Regression test: model.plot() used to raise NameError because the
    # `visualization` import in model.py was commented out.
    out = tmp_path / "plot_run.nc"
    png = tmp_path / "plot.png"

    model.run(NJ=18, NK=9, TF=0.0, OUT=str(out))
    model.plot(save=str(png))

    assert png.exists()


def test_run_writes_zarr_matching_netcdf(tmp_path):
    # A `.zarr` output path writes a Zarr store holding the same data,
    # dimensions and attributes as the NetCDF output of the same run.
    import numpy as np
    import xarray as xr

    nc = tmp_path / "run.nc"
    zr = tmp_path / "run.zarr"

    model.run(NJ=18, NK=9, TF=0.025, DT=15.0, OUT=str(nc))
    model.run(NJ=18, NK=9, TF=0.025, DT=15.0, OUT=str(zr))

    with xr.open_dataset(nc, decode_times=False) as ds_nc, xr.open_dataset(
        zr, engine="zarr", decode_times=False
    ) as ds_zr:
        assert dict(ds_zr.sizes) == dict(ds_nc.sizes)
        assert ds_zr.sizes["time"] > 1
        assert ds_zr.attrs == ds_nc.attrs
        for name in ds_nc.variables:
            assert ds_zr[name].dims == ds_nc[name].dims
            assert ds_zr[name].dtype == ds_nc[name].dtype
            assert ds_zr[name].attrs == ds_nc[name].attrs
            np.testing.assert_array_equal(ds_zr[name].values, ds_nc[name].values)


def test_plot_reads_zarr_output(tmp_path):
    out = tmp_path / "plot_run.zarr"
    png = tmp_path / "plot.png"

    model.run(NJ=18, NK=9, TF=0.0, OUT=str(out))
    model.plot(var_name="T", save=str(png))

    assert png.exists()


def test_output_interval_rounds_to_whole_time_steps(tmp_path):
    # Regression test: an output interval that is not a whole number of
    # time steps (here 72 s with DT=25 s) used to never write after the
    # initial state, because the step test used a float modulo.
    from globagrim.driver import output_every

    assert output_every(0, 15.0) == 1
    assert output_every(0.1, 30.0) == 12
    assert output_every(0.02, 25.0) == 3
    assert output_every(0.001, 15.0) == 1

    out = tmp_path / "int.nc"
    model.run(NJ=18, NK=9, TF=0.1, DT=25.0, INT=0.02, OUT=str(out))
    with Dataset(out) as ds:
        # initial state + every 3rd of the 14 time steps
        assert ds.dimensions["time"].size == 1 + 14 // 3

    # INT persists across model.run() calls; restore the default for the
    # tests that follow
    from globagrim.variables import global_const

    global_const.output_int = 0


def test_run_keeps_output_interval_across_calls(tmp_path):
    # Regression test: INT was reset to 0 on every call that omitted it,
    # unlike every other model.run() parameter.
    from globagrim.variables import global_const

    model.run(NJ=18, NK=9, TF=0.0, INT=0.5, OUT=str(tmp_path / "a.nc"))
    model.run(OUT=str(tmp_path / "b.nc"))
    assert global_const.output_int == 0.5
    model.run(INT=0, OUT=str(tmp_path / "c.nc"))


def test_auto_time_step_scales_with_grid():
    from globagrim.stability import auto_dt, max_stable_dt

    # the long-standing default grid keeps its 15 s time step
    assert auto_dt(144, 72) == 15.0
    assert auto_dt(72, 36) == 60.0
    for NJ, NK in [(36, 18), (72, 36), (144, 72), (288, 144)]:
        assert auto_dt(NJ, NK) < max_stable_dt(NJ, NK)
    # finer grid -> smaller limit
    assert max_stable_dt(288, 144) < max_stable_dt(144, 72) < max_stable_dt(72, 36)


def test_run_rejects_misspelled_parameter():
    import pytest

    with pytest.raises(TypeError, match="Did you mean 'DT'"):
        model.run(dt=60)
    with pytest.raises(TypeError, match="Did you mean 'var_name'"):
        model.plot(var="U")
    with pytest.raises(ValueError, match="DT must be"):
        model.run(DT=-5)


def test_unstable_run_stops_with_clear_error(tmp_path):
    # Regression test: a time step above the stability limit used to run to
    # the end and silently fill the output with NaN.
    import numpy as np
    import pytest
    import xarray as xr

    from globagrim.stability import ModelInstabilityError

    out = tmp_path / "unstable.nc"
    try:
        with pytest.warns(UserWarning, match="stability limit"):
            with pytest.raises(ModelInstabilityError, match="DT='auto'"):
                model.run(NJ=36, NK=18, TF=24, DT=1200, INT=1, OUT=str(out))
    finally:
        model.run(DT="auto", TF=0.0, OUT=str(tmp_path / "reset.nc"))

    # the output up to the last stable step stays readable and finite
    with xr.open_dataset(out, decode_times=False) as ds:
        assert ds.sizes["time"] >= 1
        assert np.isfinite(ds["U"].values).all()


def test_experiment_3_instability_is_not_blamed_on_time_step(tmp_path):
    # Experiment 3 (random wind field) is meant to become unstable even with
    # a stable time step; the error must not tell students to shrink DT.
    import numpy as np
    import pytest

    from globagrim.stability import ModelInstabilityError

    np.random.seed(0)
    with pytest.raises(ModelInstabilityError, match="not the cause") as err:
        model.run(
            NJ=72, NK=36, TF=24, DT="auto", IEXP=3, INT=6,
            OUT=str(tmp_path / "exp3.nc"),
        )
    assert "smaller DT" not in str(err.value)
    model.run(IEXP=1, TF=0.0, OUT=str(tmp_path / "reset.nc"))


def _centre_depth(path):
    # depth of the low at its centre (180 E, 45 N) relative to 1000 hPa
    import xarray as xr

    with xr.open_dataset(path) as ds:
        return 1000 - ds["PSG"].sel(lon=180, lat=45, method="nearest").values


def test_rotation_holds_part_of_the_low(tmp_path):
    # experiment 5 is experiment 1 without rotation: the low disappears,
    # while with rotation part of it stays (geostrophic adjustment)
    for e in (1, 5):
        model.run(NJ=72, NK=36, IEXP=e, TF=6, INT=3, DT="auto", OUT=str(tmp_path / f"low{e}.nc"))
    rotating = _centre_depth(tmp_path / "low1.nc")
    not_rotating = _centre_depth(tmp_path / "low5.nc")
    assert rotating[-1] > 0.1 * rotating[0]
    assert abs(not_rotating[-1]) < 0.05 * not_rotating[0]


def test_balanced_flow_stays_nearly_unchanged(tmp_path):
    import numpy as np
    import xarray as xr

    out = tmp_path / "balanced.nc"
    model.run(NJ=72, NK=36, IEXP=6, TF=12, INT=6, DT="auto", OUT=str(out))
    with xr.open_dataset(out) as ds:
        change = abs(ds["PSG"] - ds["PSG"].isel(time=0)).max().values
        # the flow itself is strong: pressure varies by > 100 hPa pole to equator
        assert float(ds["PSG"].isel(time=0).max() - ds["PSG"].isel(time=0).min()) > 100
    assert change < 0.5  # hPa


def test_pressure_pulse_reaches_the_antipode(tmp_path):
    import numpy as np
    import xarray as xr

    out = tmp_path / "pulse.nc"
    model.run(NJ=72, NK=36, IEXP=4, TF=26, INT=1, DT="auto", OUT=str(out))
    with xr.open_dataset(out) as ds:
        # opposite side of the globe from Hunga Tonga (175.4 W, 20.5 S)
        anti = np.abs(ds["PSG"].sel(lon=4.6, lat=20.5, method="nearest").values - 1000)
    assert anti[:12].max() < 0.01  # nothing arrives in the first 12 hours
    assert anti[16:].max() > 0.1  # the wave arrives after about 20 hours


def test_unknown_experiment_is_rejected():
    import pytest

    with pytest.raises(ValueError, match="no experiment IEXP=8"):
        model.run(IEXP=8)


def test_diffusion_laplacian_matches_analytic_result():
    # The diffusion term is FKD * laplacian; for the field sin(latitude) the
    # spherical laplacian is exactly -2 / a^2 * sin(latitude).
    import numpy as np

    from globagrim import grid, trend
    from globagrim.boundary_conditions import _apply
    from globagrim.variables import global_array as ga
    from globagrim.variables import global_const as gc
    from globagrim.variables import global_int as gi

    saved = (gc.NJ, gc.NK, gc.NL, gc.LDIFF, gc.FKD)
    try:
        gc.NJ, gc.NK, gc.NL = 72, 36, 1
        ga.reset()
        gi.reset()
        grid.grid()
        field = np.sin(ga.phi)[None, :] * np.ones((gc.NJ + 2, 1))
        ga.t[:, :, 0] = gc.PS0 * field  # mass-weighted, with ps = 0
        _apply(gc.NJ, gc.NK, ga.ps, ga.phis, ga.u, ga.v, ga.t)
        ga.ta[:] = ga.t
        gc.LDIFF, gc.FKD = True, 1.0
        trend.trend()
        inner = (slice(1, gc.NJ + 1), slice(1, gc.NK + 1), 0)
        got = ga.difft[inner] / gc.PS0
        exact = -2.0 / gc.RE**2 * field[inner[:2]]
        assert np.abs(got - exact).max() < 0.01 * np.abs(exact).max()
    finally:
        gc.NJ, gc.NK, gc.NL, gc.LDIFF, gc.FKD = saved


def test_diffusion_and_filter_are_off_by_default_and_change_results(tmp_path):
    import numpy as np
    import xarray as xr

    from globagrim.variables import global_const

    assert global_const.LDIFF is False and global_const.LFIL is False
    runs = {
        "plain": dict(),
        "diff": dict(LDIFF=True),
        "fil": dict(LFIL=True),
    }
    psg = {}
    for name, switches in runs.items():
        out = tmp_path / f"{name}.nc"
        settings = dict(LDIFF=False, LFIL=False)
        settings.update(switches)
        model.run(
            NJ=36, NK=18, TF=2, DT="auto", IEXP=1, INT=1, OUT=str(out), **settings
        )
        with xr.open_dataset(out) as ds:
            psg[name] = ds["PSG"].values
    assert not np.array_equal(psg["plain"], psg["diff"])
    assert not np.array_equal(psg["plain"], psg["fil"])
    model.run(LDIFF=False, LFIL=False, TF=0.0, OUT=str(tmp_path / "reset.nc"))


def test_diffusion_lowers_auto_time_step_on_fine_grids():
    from globagrim.stability import auto_dt, diffusion_dt_limit, max_stable_dt

    # on the default grid the wave (CFL) limit is the stricter one ...
    assert diffusion_dt_limit(144, 72, 2e5) > max_stable_dt(144, 72)
    assert auto_dt(144, 72, 2e5) == auto_dt(144, 72) == 15.0
    # ... on the 1.25 degree grid the diffusion limit is
    assert diffusion_dt_limit(288, 144, 2e5) < max_stable_dt(288, 144)
    assert auto_dt(288, 144, 2e5) < auto_dt(288, 144)


def test_invalid_switch_values_are_rejected():
    import pytest

    with pytest.raises(ValueError, match="LDIFF must be True or False"):
        model.run(LDIFF="yes")
    with pytest.raises(ValueError, match="FKD must be a positive number"):
        model.run(FKD=-1)
    with pytest.raises(ValueError, match="NTFIL must be a non-negative number"):
        model.run(NTFIL=-2)
    with pytest.raises(ValueError, match="LSPONGE must be True or False"):
        model.run(LSPONGE=1)
    with pytest.raises(ValueError, match="TSPONGE must be a positive number"):
        model.run(TSPONGE=0)
    with pytest.raises(ValueError, match="SPONGE_BASE must be a sigma level"):
        model.run(SPONGE_BASE=1.5)
    with pytest.raises(ValueError, match="LFRIC must be True or False"):
        model.run(LFRIC="on")
    with pytest.raises(ValueError, match="TFRIC must be a positive number"):
        model.run(TFRIC=-1)
    with pytest.raises(ValueError, match="FRIC_TOP must be a sigma level"):
        model.run(FRIC_TOP=0)


def test_usable_cpus_respects_container_limits(monkeypatch):
    # A container limited to 2 CPUs by a cgroup quota, on a 64-CPU machine,
    # should run 2 threads, not 64.
    import builtins
    import io
    import os

    import globagrim

    files = {"/sys/fs/cgroup/cpu.max": "200000 100000\n"}
    real_open = builtins.open

    def fake_open(path, *args, **kwargs):
        if path in files:
            return io.StringIO(files[path])
        if str(path).startswith("/sys/fs/cgroup"):
            raise FileNotFoundError(path)
        return real_open(path, *args, **kwargs)

    monkeypatch.setattr(builtins, "open", fake_open)
    monkeypatch.setattr(os, "sched_getaffinity", lambda pid: set(range(64)), raising=False)
    assert globagrim._usable_cpus() == 2

    files["/sys/fs/cgroup/cpu.max"] = "max 100000\n"  # no quota
    assert globagrim._usable_cpus() == 64

    files.clear()  # cgroup v1, quota of half a CPU
    files["/sys/fs/cgroup/cpu/cpu.cfs_quota_us"] = "50000\n"
    files["/sys/fs/cgroup/cpu/cpu.cfs_period_us"] = "100000\n"
    assert globagrim._usable_cpus() == 1


def test_sponge_rates_profile():
    import numpy as np

    from globagrim.trend import sponge_rates

    sigmah = (np.arange(20) + 0.5) / 20  # the default 20 levels, top first
    rate = sponge_rates(sigmah, TSPONGE=6.0, SPONGE_BASE=0.2)
    top = 1 / (6 * 3600)
    assert np.isclose(rate[0], top)  # exactly 1/TSPONGE at the top level
    assert np.all(np.diff(rate[:4]) < 0)  # weakening downwards
    assert np.all(rate[4:] == 0)  # nothing below sigma 0.2


def test_sponge_damps_waves_but_not_zonal_flow(tmp_path):
    import numpy as np
    import xarray as xr

    def top_level(iexp, sponge):
        out = tmp_path / f"e{iexp}_{sponge}.nc"
        model.run(NJ=36, NK=18, TF=12, DT="auto", IEXP=iexp, INT=12,
                  OUT=str(out), LSPONGE=sponge, TSPONGE=2.0)
        with xr.open_dataset(out) as ds:
            return ds["U"].isel(time=-1).values, ds["V"].isel(time=-1).values

    # experiment 6 is zonally uniform: the sponge must not change it
    u0, v0 = top_level(6, False)
    u1, v1 = top_level(6, True)
    np.testing.assert_allclose(u1, u0, rtol=1e-5, atol=1e-5)  # float32 rounding only
    # experiment 4's pressure pulse sends waves upwards: the sponge damps
    # the wind they cause at the top level
    u0, v0 = top_level(4, False)
    u1, v1 = top_level(4, True)
    assert np.abs(v1[0]).max() < 0.5 * np.abs(v0[0]).max()  # level 0 = top
    model.run(LSPONGE=False, TSPONGE=3.0, OUT=str(tmp_path / "reset.nc"), TF=0.0)


def test_friction_rates_profile():
    import numpy as np

    from globagrim.trend import friction_rates

    sigmah = (np.arange(20) + 0.5) / 20  # the default 20 levels, top first
    rate = friction_rates(sigmah, TFRIC=24.0, FRIC_TOP=0.7)
    bottom = 1 / (24 * 3600)
    assert np.all(rate[sigmah <= 0.7] == 0)  # nothing above the boundary layer
    assert np.all(np.diff(rate[sigmah > 0.7]) > 0)  # strongest near the ground
    assert 0.9 * bottom < rate[-1] < bottom  # lowest level (sigma 0.975)


def test_friction_slows_the_wind_near_the_ground(tmp_path):
    import numpy as np
    import xarray as xr

    def wind(fric):
        out = tmp_path / f"f{fric}.nc"
        model.run(NJ=36, NK=18, TF=12, DT="auto", IEXP=6, INT=12,
                  OUT=str(out), LFRIC=fric, TFRIC=6.0)
        with xr.open_dataset(out) as ds:
            return np.abs(ds["U"].isel(time=-1).values).mean(axis=(1, 2))

    without, with_fric = wind(False), wind(True)
    change = 1 - with_fric / without
    assert change[-1] > 0.2  # lowest level: clearly slower
    # higher up the wind only changes indirectly, through the pressure field
    assert change[0] < 0.5 * change[-1]
    model.run(LFRIC=False, TFRIC=24.0, OUT=str(tmp_path / "reset.nc"), TF=0.0)


def test_vertical_terms_conserve_mass_in_each_column():
    # Regression test: the vertical sums skipped the top level and the
    # vertical advection skipped the lowest level (leftovers of the Fortran
    # 1..NL indexing), so a column's mass budget was wrong.
    import numpy as np

    from globagrim import boundary_conditions, grid, trend
    from globagrim.variables import global_array as ga, global_const as gc, global_int

    model.run(NJ=36, NK=18, TF=0.0, IEXP=1, LDIFF=False, OUT="vt.nc")
    rng = np.random.default_rng(0)
    ga.u[:] = rng.normal(0, 10, ga.u.shape) * gc.PS0
    ga.v[:] = rng.normal(0, 10, ga.v.shape) * gc.PS0
    ga.t[:] = rng.normal(0, 5, ga.t.shape) * gc.PS0
    boundary_conditions.boundary_conditions()
    ga.ua[:], ga.va[:], ga.ta[:], ga.psa[:] = ga.u, ga.v, ga.t, ga.ps
    trend.trend()

    inner = (slice(1, gc.NJ + 1), slice(1, gc.NK + 1))
    dsig = global_int.dsig
    # surface pressure tendency = minus the divergence of the whole column
    np.testing.assert_allclose(
        ga.pst[inner], -(ga.d[inner] * dsig).sum(axis=-1), rtol=1e-6, atol=1e-12
    )
    # vertical advection only moves u, v and t between levels
    for x in (ga.vdivu, ga.vdivv, ga.vdivt):
        col = (x[inner] * dsig).sum(axis=-1)
        assert np.abs(col).max() < 1e-6 * np.abs(x[inner]).max()
    import os
    os.remove("vt.nc")


def test_topography_has_the_real_mountains(tmp_path):
    import xarray as xr

    for NJ in (72, 144):  # coarser than the data, and the same resolution
        out = tmp_path / f"terrain{NJ}.nc"
        model.run(NJ=NJ, NK=NJ // 2, IEXP=7, TF=0.0, OUT=str(out))
        with xr.open_dataset(out) as ds:
            def height(lat, lon):
                return float(ds["SE"].sel(lat=lat, lon=lon, method="nearest"))

            assert height(33, 88) > 4000  # Tibet
            assert height(73, 320) > 2500  # Greenland
            assert height(-85, 90) > 2000  # Antarctica
            assert height(0, 200) < 30  # Pacific
            assert float(ds["SE"].min()) >= 0
            # the pressure at 5000 m is about half of that at sea level
            assert 450 < float(ds["PSG"].min()) < 600


def test_air_at_rest_over_mountains_stays_at_rest(tmp_path, monkeypatch):
    # Regression test: the pressure gradient force and the terrain slope did
    # not cancel, so air at rest reached 98 m/s within 6 hours.
    import numpy as np
    import xarray as xr

    from globagrim import init

    monkeypatch.setitem(init.EXPERIMENTS, 7, ("at rest", lambda: init.flow_over_topography(u0=0.0)))
    out = tmp_path / "rest.nc"
    model.run(NJ=72, NK=36, IEXP=7, TF=6, INT=6, DT="auto", OUT=str(out))
    with xr.open_dataset(out) as ds:
        assert float(ds["SE"].max()) > 4000
        assert float(np.abs(ds["U"]).max()) < 1e-6
        assert float(np.abs(ds["V"]).max()) < 1e-6


def test_flow_over_topography_is_deflected_and_stable(tmp_path):
    import numpy as np
    import xarray as xr

    out = tmp_path / "topography.nc"
    model.run(NJ=72, NK=36, IEXP=7, TF=24, INT=24, DT="auto", OUT=str(out))
    with xr.open_dataset(out) as ds:
        assert float(np.abs(ds["V"].isel(time=0)).max()) == 0
        assert float(np.abs(ds["V"].isel(time=-1)).max()) > 5
