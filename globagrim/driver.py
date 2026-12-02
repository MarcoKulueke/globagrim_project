import numpy as np
from numba import njit, prange  # type: ignore


@njit(cache=True)
def _step(new, old, tend, c):
    # new = old + c * tend, elementwise and in place (no temporaries);
    # reshape (unlike ravel) refuses non-contiguous arrays instead of
    # silently writing into a copy
    a = new.reshape(new.size)
    b = old.reshape(old.size)
    d = tend.reshape(tend.size)
    for i in range(a.size):
        a[i] = b[i] + c * d[i]


# limits of a physically meaningful model state; anything beyond them means
# the run has become unstable (checked every time step, before output)
MAX_WIND = 1000.0  # m/s


@njit(parallel=True, cache=True)
def _state_is_valid(ps, u, v, t, PS0, max_wind):
    # False if any value is NaN or infinite, any absolute surface pressure is
    # outside (0, 2 * PS0), or any wind component exceeds max_wind; u and v
    # are mass-weighted (wind * surface pressure)
    bad = 0
    for j in prange(ps.shape[0]):
        for k in range(ps.shape[1]):
            p = ps[j, k] + PS0
            if not (p > 0.0 and p < 2.0 * PS0):  # also catches NaN
                bad += 1
                continue
            limit = max_wind * p
            for l in range(u.shape[2]):
                if not (
                    abs(u[j, k, l]) <= limit
                    and abs(v[j, k, l]) <= limit
                    and np.isfinite(t[j, k, l])
                ):
                    bad += 1
    return bad == 0


def resolve_time_step(DT_setting, NJ, NK):
    """Turn the DT parameter into a time step in seconds.

    ``"auto"`` picks a stable time step for the grid. A number is used as
    given, with a warning if it is above the estimated stability limit.
    """
    import warnings
    from . import stability

    limit = stability.max_stable_dt(NJ, NK)
    if isinstance(DT_setting, str) and DT_setting.lower() == "auto":
        return stability.auto_dt(NJ, NK)
    DT = float(DT_setting)
    if DT > limit:
        warnings.warn(
            f"The time step DT={DT:g} s is larger than the estimated stability "
            f"limit of about {limit:.0f} s for this {NJ} x {NK} grid, so the "
            f"model will probably become unstable. Use DT='auto' to let the "
            f"model choose a stable time step, or a DT below {limit:.0f} s.",
            stacklevel=4,
        )
    return DT


def output_every(output_int, DT):
    """Number of model time steps between two outputs.

    ``output_int`` is the output interval in hours; ``0`` writes every time
    step. Intervals that are not a whole number of time steps are rounded to
    the nearest one (at least one).
    """
    if output_int == 0:
        return 1
    return max(1, int(round(output_int * 3600 / DT)))


def globagrim():
    from .variables import global_const, global_int, global_array
    from . import grid
    from . import init
    from . import boundary_conditions
    from . import trend
    from . import output
    from . import stability

    ga = global_array

    def time_step(c):
        # new state = state at the previous time level + c * trend
        _step(ga.psn, ga.psa, ga.pst, c)
        _step(ga.un, ga.ua, ga.ut, c)
        _step(ga.vn, ga.va, ga.vt, c)
        _step(ga.tn, ga.ta, ga.tt, c)

    def rotate_time_levels():
        # past <- present <- future; the arrays are swapped rather than
        # copied, and the old past arrays are reused for the next future
        ga.psa, ga.ps, ga.psn = ga.ps, ga.psn, ga.psa
        ga.ua, ga.u, ga.un = ga.u, ga.un, ga.ua
        ga.va, ga.v, ga.vn = ga.v, ga.vn, ga.va
        ga.ta, ga.t, ga.tn = ga.t, ga.tn, ga.ta

    #
    #     global atmospheric grid point model [GlobAGiM]
    #
    # reset shared model state so a new model.run() in the same session
    # starts from a clean slate instead of reusing arrays/counters sized
    # or populated by a previous run
    global_array.reset()
    global_int.reset()

    global_const.DT = resolve_time_step(
        global_const.DT_setting, global_const.NJ, global_const.NK
    )
    dt_limit = stability.max_stable_dt(global_const.NJ, global_const.NK)

    nt = init.num_time_steps()
    nout = output_every(global_const.output_int, global_const.DT)
    # progress is reported about ten times per run (and on the last step)
    nprint = max(1, nt // 10)

    print("Number of longitudes: ", global_const.NJ)
    print("Number of latitudes: ", global_const.NK)
    print(
        "Time step: ",
        global_const.DT,
        " s",
        " (chosen automatically)" if isinstance(global_const.DT_setting, str) else "",
        f" - estimated stability limit for this grid: about {dt_limit:.0f} s",
        sep="",
    )
    print("Number of model time steps: ", nt)
    print("Output every ", nout, " model time steps")

    def check_stable(n):
        # stop as soon as the state is no longer valid, before that state is
        # written to the output
        if _state_is_valid(ga.ps, ga.u, ga.v, ga.t, global_const.PS0, MAX_WIND):
            return
        hours = (n + 1) * global_const.DT / 3600
        if global_const.DT > dt_limit:
            cause = (
                f"The time step DT={global_const.DT:g} s is larger than the "
                f"estimated stability limit of about {dt_limit:.0f} s for "
                f"this {global_const.NJ} x {global_const.NK} grid. Use "
                f"DT='auto' or a DT below {dt_limit:.0f} s."
            )
        else:
            cause = (
                f"The time step DT={global_const.DT:g} s is within the estimated "
                f"stability limit of about {dt_limit:.0f} s for this grid, so "
                f"the time step is probably not the cause: the model has no "
                f"diffusion or time filter, so small-scale disturbances can grow "
                f"until the run breaks down (experiment 3, the random wind "
                f"field, is set up to show exactly this)."
            )
        raise stability.ModelInstabilityError(
            f"The model became unstable after {hours:.2f} model hours (time "
            f"step {n}): the model state contains NaN, infinite or unphysical "
            f"values (surface pressure outside 0-{2 * global_const.PS0 / 100:.0f} "
            f"hPa or winds above {MAX_WIND:.0f} m/s). "
            f"{cause} The output up to the last stable output step was "
            f"written to {global_const.output_path}."
        )

    def progress(n):
        if (n + 1) % nprint == 0 or n == nt - 1:
            print(
                "Model time step: ",
                n,
                ", Elapsed model time: ",
                (n + 1) * global_const.DT / 60,
                " minutes",
            )

    #
    #     init model grid
    #
    grid.grid()
    #
    #     init variabales
    #
    init.init_case()
    #
    #     apply boundary conditions
    #
    boundary_conditions.boundary_conditions()
    #
    #     calculate trend
    #
    trend.trend()
    #
    #     init output
    #
    # the initial state plus every nout-th of the nt time steps
    output.init_output(n_out=1 + nt // nout)
    #
    #     fill output
    #
    output.fill_output()
    #
    #     first time step with Euler method: psa/ua/va/ta hold the initial
    #     state here, so after rotating the time levels the present state
    #     is the Euler step and the past state is the initial state
    #
    try:
        ga.psa[:, :] = ga.ps
        ga.ua[:, :, :] = ga.u
        ga.va[:, :, :] = ga.v
        ga.ta[:, :, :] = ga.t
        time_step(global_const.DT)
        rotate_time_levels()
        n = 0
        check_stable(n)

        global_int.ti = global_int.ti + global_const.DT
        progress(n)

        if nout == 1:
            global_int.ntout += 1
            output.fill_output()

        #
        #     time loop
        #
        for n in range(1, nt):
            #
            #       calculate trend
            #
            trend.trend()
            #
            #       time step with Leap-Frog
            #
            time_step(2.0 * global_const.DT)
            rotate_time_levels()
            #
            #       apply boundary conditions
            #
            boundary_conditions.boundary_conditions()
            check_stable(n)
            progress(n)

            global_int.ti = global_int.ti + global_const.DT

            if (n + 1) % nout == 0:
                global_int.ntout += 1
                output.fill_output()
    finally:
        # also on errors, so the output written so far is complete and
        # readable
        output.close()


if __name__ == "__main__":
    globagrim()
