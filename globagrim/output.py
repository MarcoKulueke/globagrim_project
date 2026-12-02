import numpy as np
import netCDF4
from netCDF4 import Dataset
from datetime import datetime
import os
from numba import njit  # type: ignore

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


@njit(cache=True)
def _to_output_order(field, offset, scale):
    # model arrays are (lon, lat, level) with one boundary row on each side;
    # output is float32 (level, lat, lon) without the boundary rows
    nj = field.shape[0] - 2
    nk = field.shape[1] - 2
    nl = field.shape[2]
    out = np.empty((nl, nk, nj), dtype=np.float32)
    for l in range(nl):
        for k in range(nk):
            for j in range(nj):
                out[l, k, j] = (field[j + 1, k + 1, l] + offset) / scale
    return out


def _current_fields():
    """Time-dependent output fields at the current model time step."""
    psg = global_array.psg[:, :, np.newaxis]
    return {
        "PSG": _to_output_order(psg, 0.0, 100.0)[0],  # Pa -> hPa
        "T": _to_output_order(global_array.tw, global_const.T0, 1.0),
        "U": _to_output_order(global_array.uw, 0.0, 1.0),
        "V": _to_output_order(global_array.vw, 0.0, 1.0),
    }


# ---------------------------------------------------------------------------
# NetCDF
# ---------------------------------------------------------------------------


def _init_netcdf():
    global out, nc_vars, nc_start_time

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
    nc_start_time = _start_time()
    nc_vars["time"][0] = nc_start_time

    out.setncatts(GLOBAL_ATTRS)


def _fill_netcdf():
    n = global_int.ntout
    if n == 0:
        nc_vars["SE"][:, :] = _surface_elevation()

    nc_vars["time"][n] = global_int.ti + nc_start_time

    for name, values in _current_fields().items():
        nc_vars[name][n, ...] = values


def _close_netcdf():
    out.close()


# ---------------------------------------------------------------------------
# Zarr
# ---------------------------------------------------------------------------


# Target size of one Zarr chunk of a time-dependent field. Output steps are
# collected in memory until a chunk is full and then written in one call:
# zarr-python's per-write overhead (async dispatch, one chunk file each) is
# far larger than the cost of compressing and storing the data itself.
ZARR_CHUNK_BYTES = 8 * 2**20


def _init_zarr(n_out):
    global zarr_arrays, zarr_n_out, zarr_buffer, zarr_block_start, zarr_steps
    # the store is created on the first fill_output() call, once the initial
    # fields are known; later output steps are written along `time`
    zarr_arrays = None
    zarr_n_out = n_out
    zarr_buffer = None
    zarr_block_start = 0
    zarr_steps = 1


def _flush_zarr(count):
    # write the first `count` buffered steps, starting at zarr_block_start
    global zarr_block_start
    if count == 0:
        return
    end = zarr_block_start + count
    for name, arr in zarr_arrays.items():
        if end > arr.shape[0]:
            # more output steps than announced to init_output(): grow
            arr.resize((end,) + arr.shape[1:])
        arr[zarr_block_start:end, ...] = zarr_buffer[name][:count]
    zarr_block_start = end


def _fill_zarr():
    global zarr_arrays, zarr_buffer, zarr_steps
    import xarray as xr
    import zarr

    n = global_int.ntout
    values = _current_fields()
    values["time"] = global_int.ti + _start_time()

    if n == 0:
        # output steps per chunk: about ZARR_CHUNK_BYTES per chunk of the
        # largest field, but no more than the run will write
        step_bytes = values["T"].nbytes
        zarr_steps = max(1, ZARR_CHUNK_BYTES // step_bytes)
        if zarr_n_out is not None:
            zarr_steps = max(1, min(zarr_steps, zarr_n_out))

        data_vars = {
            "SE": (VAR_DIMS["SE"], _surface_elevation(), VAR_ATTRS["SE"]),
        }
        for name in TIME_VARS:
            data_vars[name] = (VAR_DIMS[name], values[name][np.newaxis], VAR_ATTRS[name])
        ds = xr.Dataset(
            data_vars,
            coords={
                "lon": ("lon", _lon(), COORD_ATTRS["lon"]),
                "lat": ("lat", _lat(), COORD_ATTRS["lat"]),
                "time": ("time", np.array([values["time"]]), COORD_ATTRS["time"]),
            },
            attrs=GLOBAL_ATTRS,
        )
        encoding = {
            name: {"chunks": (zarr_steps,) + values[name].shape} for name in TIME_VARS
        }
        encoding["time"] = {"chunks": (1024,), "_FillValue": None}
        encoding["lon"] = {"_FillValue": None}
        encoding["lat"] = {"_FillValue": None}
        # metadata is consolidated in close(), after all steps are written
        ds.to_zarr(
            global_const.output_path, mode="w", encoding=encoding, consolidated=False
        )
        group = zarr.open_group(global_const.output_path, mode="r+")
        # keep the array handles: looking them up in the group re-reads
        # their metadata from disk every time
        zarr_arrays = {name: group[name] for name in ("time",) + TIME_VARS}
        if zarr_n_out is not None and zarr_n_out > 1:
            # size the time axis once for the whole run instead of resizing
            # (and rewriting the metadata of) every array at every step
            for arr in zarr_arrays.values():
                arr.resize((zarr_n_out,) + arr.shape[1:])
        zarr_buffer = {
            name: np.empty((zarr_steps,) + np.shape(values[name]), dtype=arr.dtype)
            for name, arr in zarr_arrays.items()
        }

    # buffer this step; write the block once it fills a whole chunk (the
    # first block also rewrites step 0, already stored by to_zarr above)
    i = n - zarr_block_start
    for name, buf in zarr_buffer.items():
        buf[i] = values[name]
    if i + 1 == zarr_steps:
        _flush_zarr(zarr_steps)


def _close_zarr():
    global zarr_arrays, zarr_buffer
    import warnings
    import zarr

    # write the last, partly filled block
    _flush_zarr(global_int.ntout + 1 - zarr_block_start)
    # if the run stopped early (e.g. it became unstable), drop the time
    # steps that were sized up front but never written
    n_written = global_int.ntout + 1
    for arr in zarr_arrays.values():
        if arr.shape[0] > n_written:
            arr.resize((n_written,) + arr.shape[1:])
    with warnings.catch_warnings():
        # Zarr v3 has no consolidated-metadata spec yet; zarr-python and
        # xarray support it anyway and it speeds up opening the store
        warnings.filterwarnings("ignore", message=".*[Cc]onsolidated metadata.*")
        zarr.consolidate_metadata(global_const.output_path)
    zarr_arrays = None
    zarr_buffer = None


# ---------------------------------------------------------------------------
# public interface used by the driver
# ---------------------------------------------------------------------------


def init_output(n_out=None):
    """Create the output file or store.

    ``n_out`` is the total number of output steps the run will write, if
    known; the Zarr writer uses it to size the time axis once up front.
    """
    print("Init: ", os.path.join(os.getcwd(), global_const.output_path))
    if is_zarr(global_const.output_path):
        _init_zarr(n_out)
    else:
        _init_netcdf()


def fill_output():
    if global_int.ntout == 0:
        print("Write initial conditions to output.")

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
