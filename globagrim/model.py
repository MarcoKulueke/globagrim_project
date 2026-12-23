import difflib

from .constants import global_const
from . import driver

RUN_PARAMETERS = (
    "NJ", "NK", "NL", "TF", "DT", "IEXP", "INT", "OUT",
    "LDIFF", "FKD", "LFIL", "NTFIL", "LSPONGE", "TSPONGE", "SPONGE_BASE",
    "LFRIC", "TFRIC", "FRIC_TOP",
)
PLOT_PARAMETERS = ("var_name", "out_step", "center", "min_max", "save")


def _check_parameters(kwargs, valid, function):
    """Raise a TypeError naming any parameter not in ``valid``.

    Without this check a misspelled parameter (``dt=60`` instead of
    ``DT=60``) would be silently ignored.
    """
    for name in kwargs:
        if name in valid:
            continue
        suggestion = [p for p in valid if p.lower() == name.lower()]
        if not suggestion:
            suggestion = difflib.get_close_matches(name, valid, n=1)
        if not suggestion:
            suggestion = [p for p in valid if p.lower().startswith(name.lower())]
        hint = f" Did you mean '{suggestion[0]}'?" if suggestion else ""
        raise TypeError(
            f"{function}() got an unknown parameter '{name}'.{hint} "
            f"Valid parameters are: {', '.join(valid)}."
        )


def run(**kwargs):
    """Integrate the model forward in time and write the result to NetCDF or Zarr.

    All parameters are optional; any parameter you omit keeps whatever
    value it had on the previous call (the first call uses the built-in
    defaults from :mod:`globagrim.constants`).

    :param int NJ: Number of west-east circles of longitude.
    :param int NK: Number of north-south circles of latitude.
    :param int NL: Number of vertical levels.
    :param float TF: Total integration time, in hours.
    :param DT: Integration time step, in seconds, or ``"auto"`` (the
        default) to use a stable time step for the chosen grid. The finer
        the grid, the smaller the time step has to be (see
        :mod:`globagrim.stability`); a DT above the estimated limit gives a
        warning, and a run that becomes unstable stops with a
        :class:`~globagrim.stability.ModelInstabilityError`.
    :param int IEXP: Experiment number selecting the initial condition -
        ``1`` low pressure system over the Pacific, ``2`` flow over an
        isolated mountain in North America, ``3`` random wind field (becomes
        unstable on purpose), ``4`` pressure pulse travelling around the
        globe, ``5`` the low of experiment 1 on a non-rotating Earth, ``6`` balanced
        westerly flow, ``7`` westerly flow over the Earth's real topography.
    :param float INT: Output interval in hours; ``0`` (the default) writes
        every time step. Intervals that are not a whole number of time steps
        are rounded to the nearest one.
    :param str OUT: Output path. A path ending in ``.zarr`` writes a Zarr
        store; any other path writes a NetCDF file.
    :param bool LDIFF: Switch on horizontal diffusion of wind and
        temperature (default ``False``). It damps small-scale noise, so runs
        stay stable for longer, but it also smooths the real flow.
    :param float FKD: Diffusion coefficient in m²/s (default ``2e5``), used
        if ``LDIFF`` is on. Larger values smooth more - and lower the
        largest stable time step on fine grids.
    :param bool LFIL: Switch on the Robert-Asselin time filter (default
        ``False``), which damps the leapfrog scheme's spurious
        "computational mode".
    :param float NTFIL: Hours from the start during which the filter is
        applied, if ``LFIL`` is on; ``0`` (the default) filters the whole
        run.
    :param bool LSPONGE: Switch on the sponge layer at the model top
        (default ``False``). In the top levels it damps the deviations of
        wind and temperature from their zonal mean, so waves that travel
        upwards are absorbed instead of being reflected at the model top.
    :param float TSPONGE: Damping time at the top model level in hours
        (default ``3``), used if ``LSPONGE`` is on; smaller values damp more
        strongly.
    :param float SPONGE_BASE: Sigma level at which the sponge layer ends
        (default ``0.2``, i.e. the top fifth of the atmosphere's mass); the
        damping fades to zero towards it.
    :param bool LFRIC: Switch on surface friction (default ``False``): a
        drag that slows the wind in the boundary layer near the ground.
    :param float TFRIC: Damping time of the wind at the ground in hours
        (default ``24``), used if ``LFRIC`` is on; the drag weakens upwards.
    :param float FRIC_TOP: Sigma level of the top of the boundary layer
        (default ``0.7``), above which there is no friction.
    :raises TypeError: for a parameter name not listed above.
    """
    _check_parameters(kwargs, RUN_PARAMETERS, "run")

    from .init import EXPERIMENTS

    IEXP = kwargs.get("IEXP", global_const.IEXP)
    if IEXP not in EXPERIMENTS:
        listing = "; ".join(f"{n}: {d}" for n, (d, _) in EXPERIMENTS.items())
        raise ValueError(f"There is no experiment IEXP={IEXP!r}. Choose one of - {listing}.")
    global_const.IEXP = IEXP

    global_const.NJ = kwargs.get("NJ", global_const.NJ)
    global_const.NK = kwargs.get("NK", global_const.NK)
    global_const.NL = kwargs.get("NL", global_const.NL)

    DT = kwargs.get("DT", global_const.DT_setting)
    if not (isinstance(DT, str) and DT.lower() == "auto"):
        if isinstance(DT, str) or not DT > 0:
            raise ValueError(f"DT must be 'auto' or a positive number of seconds, not {DT!r}.")
    global_const.DT_setting = DT
    global_const.TF = kwargs.get("TF", global_const.TF)

    global_const.output_int = kwargs.get("INT", global_const.output_int)

    global_const.output_path = kwargs.get("OUT", global_const.output_path)

    for name in ("LDIFF", "LFIL", "LSPONGE", "LFRIC"):
        value = kwargs.get(name, getattr(global_const, name))
        if not isinstance(value, bool):
            raise ValueError(f"{name} must be True or False, not {value!r}.")
        setattr(global_const, name, value)
    for name, allow_zero in (("FKD", False), ("NTFIL", True), ("TSPONGE", False), ("TFRIC", False)):
        value = kwargs.get(name, getattr(global_const, name))
        if isinstance(value, bool) or not isinstance(value, (int, float)) or value < 0 or (value == 0 and not allow_zero):
            kind = "a non-negative" if allow_zero else "a positive"
            raise ValueError(f"{name} must be {kind} number, not {value!r}.")
        setattr(global_const, name, float(value))
    for name in ("SPONGE_BASE", "FRIC_TOP"):
        value = kwargs.get(name, getattr(global_const, name))
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not 0 < value < 1:
            raise ValueError(f"{name} must be a sigma level between 0 and 1, not {value!r}.")
        setattr(global_const, name, float(value))

    driver.globagrim()


def plot(**kwargs):
    """Plot one field from the output written by the preceding run().

    :meth:`run` must have been called at least once before calling this,
    since it reads back the NetCDF file or Zarr store that call wrote. All parameters are
    optional.

    :param str var_name: Field to plot - ``SE`` (surface elevation),
        ``PSG`` (sea level pressure), ``T`` (temperature), ``U`` (zonal
        wind), or ``V`` (meridional wind).
    :param int out_step: Output time step to plot (index into the output's
        ``time`` dimension).
    :param tuple center: ``(lon, lat)`` map projection center.
    :param tuple min_max: ``(min, max)`` fixed colorbar range; omit for an
        automatic range.
    :param str save: Path to save the figure to; omit to display it
        interactively instead.
    """
    _check_parameters(kwargs, PLOT_PARAMETERS, "plot")

    from . import visualization

    var_name = kwargs.get("var_name", "PSG")
    time_step = kwargs.get("out_step", 0)
    center = kwargs.get("center", (-180.0, 0.0))
    min_max = kwargs.get("min_max", None)
    save = kwargs.get("save", None)

    visualization.plot(var_name, time_step, center, min_max, save)
