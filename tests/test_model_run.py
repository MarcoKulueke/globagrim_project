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
