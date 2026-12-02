import numpy as np
import netCDF4
from netCDF4 import Dataset
from datetime import datetime
import os

from .variables import global_const, global_str, global_int, global_array

# Model output is written either as NetCDF (default) or as a Zarr store; the
# format is chosen from the output path: a path ending in ``.zarr`` writes
# Zarr, anything else writes NetCDF. Both formats hold the same variables,
# dimensions and attributes.

REFERENCE_TIME = "08.10.1992 15:15:42.5"

COORD_ATTRS = {
    "lon": {
        "axis": "X",
        "units": "degrees_east",
        "long_name": "longitude",
        "standard_name": "longitude",
    },
    "lat": {
        "axis": "Y",
        "units": "degrees_north",
        "long_name": "latitude",
        "standard_name": "latitude",
    },
    "time": {
        "axis": "T",  # Coordinated Universal Time
        "calendar": "gregorian",
        "units": "seconds since 1992-10-8 15:15:42.5",  # Coordinated Universal Time
        "long_name": "time",
        "standard_name": "time",
    },
}

# dimensions follow the NetCDF/CF standard order (time, level, lat, lon)
VAR_DIMS = {
    "SE": ("lat", "lon"),
    "PSG": ("time", "lat", "lon"),
    "T": ("time", "level", "lat", "lon"),
    "U": ("time", "level", "lat", "lon"),
    "V": ("time", "level", "lat", "lon"),
    # "W": ("time", "level", "lat", "lon"),
    # "GP": ("time", "level", "lat", "lon"),
}

VAR_ATTRS = {
    "SE": {"units": "m", "long_name": "Surface Elevation"},
    "PSG": {
        "units": "hPa",
        "long_name": "Sea Level Pressure",
        "standard_name": "air_pressure_at_mean_sea_level",
    },
    "T": {
        "units": "K",
        "long_name": "Temperature",
        "standard_name": "air_temperature",
    },
    "U": {
        "units": "m/s",
        "long_name": "Zonal Wind",
        "standard_name": "eastward_wind",
    },
    "V": {
        "units": "m/s",
        "long_name": "Meridional Wind",
        "standard_name": "northward_wind",
    },
    # "W": {"units": "1/s", "long_name": "Vertical Speed"},
    # "GP": {"units": "J/kg", "long_name": "Geopotential", "standard_name": "geopotential"},
}

GLOBAL_ATTRS = {
    'title': "GLOBAGRIM simulation",
    # 'experiment': None,
    'Conventions': "CF-1.7",
    # 'project': None,
    'source': "globagrim v0.1",
    # 'license': None,
    'institution': "DKRZ, Germany",
    'contact': "Marco Kulueke, kulueke@dkrz.de",
    # 'frequency': None,
    # 'proj_string': "+proj: lcc +lat_1: 53.0 +lat_2: 54.0 +lat_0: 53.55 +lon_0: 10.0 +ellps: WGS84 +datum: WGS84",
    'history': "created by globagrim v0.1",
}
# `history` could contain a set of parameters provided to the `model()` call?
#
# `source`: maybe use information from the `setup.py` for this purpose
#
# These are more attributes than the CF Conventions suggest. Some are
# taken from the ACDD conventions (https://wiki.esipfed.org/Attribute_Convention_for_Data_Discovery_1-3).
# One could consider adding `geospatial_lat_resolution` and
# `geospatial_lon_resolution` if the lat and lon steps are fixed in space.

TIME_VARS = ("PSG", "T", "U", "V")


def is_zarr(path):
    """Return True if ``path`` names a Zarr store (ends in ``.zarr``)."""
    return str(path).rstrip("/\\").lower().endswith(".zarr")


def _start_time():
    # model start time in seconds since the reference time
    return (
        datetime.strptime(global_str.start_time, "%d.%m.%Y %H:%M:%S")
        - datetime.strptime(REFERENCE_TIME, "%d.%m.%Y %H:%M:%S.%f")
    ).total_seconds()


def _lon():
    return global_array.flam_deg[1 : global_const.NJ + 1]


def _lat():
    return global_array.phi_deg[1 : global_const.NK + 1]


def _surface_elevation():
    # model arrays are (lon, lat); output is (lat, lon)
    return (
        np.swapaxes(
            global_array.phis[1 : global_const.NJ + 1, 1 : global_const.NK + 1], 0, 1
        )
        / global_const.G
    ).astype("f4")


def _level_field(field):
    # model arrays are (lon, lat, level); output is (level, lat, lon)
    return np.moveaxis(
        field[1 : global_const.NJ + 1, 1 : global_const.NK + 1, :],
        [0, 1, 2],
        [2, 1, 0],
    )


def _current_fields():
    """Time-dependent output fields at the current model time step."""
    return {
        "PSG": (
            np.swapaxes(
                global_array.psg[1 : global_const.NJ + 1, 1 : global_const.NK + 1],
                0,
                1,
            )
            / 100
        ).astype("f4"),
        "T": (_level_field(global_array.tw) + global_const.T0).astype("f4"),
        "U": _level_field(global_array.uw).astype("f4"),
        "V": _level_field(global_array.vw).astype("f4"),
    }


# ---------------------------------------------------------------------------
# NetCDF
# ---------------------------------------------------------------------------


def _init_netcdf():
    global out, nc_vars

    out = Dataset(global_const.output_path, "w")

    out.createDimension("level", global_const.NL)
    out.createDimension("time", None)  # unlimited
    out.createDimension("lon", global_const.NJ)
    out.createDimension("lat", global_const.NK)

    nc_vars = {}
    for name in ("lon", "lat", "time"):
        nc_vars[name] = out.createVariable(name, "d", name, fill_value=False)
        nc_vars[name].setncatts(COORD_ATTRS[name])

    for name, dims in VAR_DIMS.items():
        nc_vars[name] = out.createVariable(
            name, "f", dims, fill_value=netCDF4.default_fillvals['f4']
        )
        nc_vars[name].setncatts(VAR_ATTRS[name])

    nc_vars["lon"][:] = _lon()
    nc_vars["lat"][:] = _lat()
    nc_vars["time"][0] = _start_time()

    out.setncatts(GLOBAL_ATTRS)


def _fill_netcdf():
    n = global_int.ntout
    if n == 0:
        nc_vars["SE"][:, :] = _surface_elevation()

    nc_vars["time"][n] = global_int.ti + nc_vars["time"][0]

    for name, values in _current_fields().items():
        nc_vars[name][n, ...] = values


def _close_netcdf():
    out.close()


# ---------------------------------------------------------------------------
# Zarr
# ---------------------------------------------------------------------------


def _init_zarr():
    global zarr_group
    # the store is created on the first fill_output() call, once the initial
    # fields are known; later output steps are appended along `time`
    zarr_group = None


def _fill_zarr():
    global zarr_group
    import xarray as xr
    import zarr

    n = global_int.ntout
    t = global_int.ti + _start_time()
    fields = _current_fields()

    if n == 0:
        data_vars = {
            "SE": (VAR_DIMS["SE"], _surface_elevation(), VAR_ATTRS["SE"]),
        }
        for name in TIME_VARS:
            data_vars[name] = (VAR_DIMS[name], fields[name][np.newaxis], VAR_ATTRS[name])
        ds = xr.Dataset(
            data_vars,
            coords={
                "lon": ("lon", _lon(), COORD_ATTRS["lon"]),
                "lat": ("lat", _lat(), COORD_ATTRS["lat"]),
                "time": ("time", np.array([t]), COORD_ATTRS["time"]),
            },
            attrs=GLOBAL_ATTRS,
        )
        # one chunk per output step for the time-dependent fields
        encoding = {
            name: {"chunks": (1,) + fields[name].shape} for name in TIME_VARS
        }
        encoding["time"] = {"chunks": (1024,), "_FillValue": None}
        encoding["lon"] = {"_FillValue": None}
        encoding["lat"] = {"_FillValue": None}
        # metadata is consolidated in close(), after all steps are appended
        ds.to_zarr(
            global_const.output_path, mode="w", encoding=encoding, consolidated=False
        )
        zarr_group = zarr.open_group(global_const.output_path, mode="r+")
        return

    # append one step along the time axis
    values = dict(fields, time=t)
    for name in ("time",) + TIME_VARS:
        arr = zarr_group[name]
        arr.resize((n + 1,) + arr.shape[1:])
        arr[n, ...] = values[name]


def _close_zarr():
    global zarr_group
    import warnings
    import zarr

    with warnings.catch_warnings():
        # Zarr v3 has no consolidated-metadata spec yet; zarr-python and
        # xarray support it anyway and it speeds up opening the store
        warnings.filterwarnings("ignore", message=".*[Cc]onsolidated metadata.*")
        zarr.consolidate_metadata(global_const.output_path)
    zarr_group = None


# ---------------------------------------------------------------------------
# public interface used by the driver
# ---------------------------------------------------------------------------


def init_output():
    print("Init: ", os.path.join(os.getcwd(), global_const.output_path))
    if is_zarr(global_const.output_path):
        _init_zarr()
    else:
        _init_netcdf()


def fill_output():
    if global_int.ntout == 0:
        print("Write initial conditions to output.")
    else:
        print("Write to output")

    if is_zarr(global_const.output_path):
        _fill_zarr()
    else:
        _fill_netcdf()


def close():
    # close output and write to file
    if is_zarr(global_const.output_path):
        _close_zarr()
    else:
        _close_netcdf()


if __name__ == "__main__":
    import grid

    grid.grid()

    import init

    init.init_case()

    import boundary_conditions

    boundary_conditions.boundary_conditions()

    init_output()
    fill_output()
    close()
