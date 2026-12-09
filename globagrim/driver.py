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


def resolve_time_step(DT_setting, NJ, NK, FKD=None):
    """Turn the DT parameter into a time step in seconds.

    ``"auto"`` picks a stable time step for the grid. A number is used as
    given, with a warning if it is above the estimated stability limit.
    """
    import warnings
    from . import stability

    limit = stability.max_stable_dt(NJ, NK, FKD)
    if isinstance(DT_setting, str) and DT_setting.lower() == "auto":
        return stability.auto_dt(NJ, NK, FKD)
    DT = float(DT_setting)
    if DT > limit:
        warnings.warn(
            f"The time step DT={DT:g} s is larger than the estimated stability "
            f"limit of about {limit:.0f} s for this {NJ} x {NK} grid"
            f"{' with diffusion' if FKD else ''}, so the "
            f"model will probably become unstable. Use DT='auto' to let the "
            f"model choose a stable time step, or a DT below {limit:.0f} s.",
            stacklevel=4,
        )
    return DT


@njit(parallel=True, cache=True)
def _asselin_filter(cur, new, old, nu):
    # Robert-Asselin filter of the present time level, in place:
    #   cur <- cur + nu * (new - 2 * cur + old)
    a = cur.reshape(cur.size)
    b = new.reshape(new.size)
    c = old.reshape(old.size)
    for i in prange(a.size):
        a[i] = a[i] + nu * (b[i] - 2.0 * a[i] + c[i])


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

    def asselin_filter():
        # The leapfrog scheme has a spurious second solution that flips sign
        # every time step (the "computational mode"); with nothing to damp
        # it, the even and odd time steps slowly drift apart. The
        # Robert-Asselin filter nudges the present state towards the mean
        # of its neighbours in time, which damps this mode. The filtered
        # state becomes the past state of the next step.
        if not global_const.LFIL:
            return
        if global_const.NTFIL > 0 and global_int.ti >= global_const.NTFIL * 3600:
            return
        nu = global_const.FILC
        _asselin_filter(ga.ps, ga.psn, ga.psa, nu)
        _asselin_filter(ga.u, ga.un, ga.ua, nu)
        _asselin_filter(ga.v, ga.vn, ga.va, nu)
        _asselin_filter(ga.t, ga.tn, ga.ta, nu)
        # restore the boundary rows from the filtered interior
        boundary_conditions._apply(
            global_const.NJ, global_const.NK, ga.ps, ga.phis, ga.u, ga.v, ga.t
        )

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

    fkd = global_const.FKD if global_const.LDIFF else None
    global_const.DT = resolve_time_step(
        global_const.DT_setting, global_const.NJ, global_const.NK, fkd
    )
    dt_limit = stability.max_stable_dt(global_const.NJ, global_const.NK, fkd)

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
    n_out = 1 + nt // nout  # the initial state plus every nout-th step
    print("Number of model time steps: ", nt)
    every = "every model time step" if nout == 1 else f"every {nout} model time steps"
    print(
        f"Output {every} ({nout * global_const.DT / 60:g} model minutes), "
        f"{n_out} outputs in total including the initial state"
    )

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
            if global_const.LDIFF:
                damping = (
                    f"the diffusion (FKD={global_const.FKD:g} m2/s) was too weak "
                    f"to damp small-scale disturbances, so they grew until the "
                    f"run broke down - a larger FKD damps them more strongly"
                )
            else:
                damping = (
                    "with diffusion switched off, nothing damps small-scale "
                    "disturbances, so they can grow until the run breaks down - "
                    "LDIFF=True (with a large enough FKD) damps them"
                )
            cause = (
                f"The time step DT={global_const.DT:g} s is within the estimated "
                f"stability limit of about {dt_limit:.0f} s for this grid, so "
                f"the time step is probably not the cause: {damping} "
                f"(experiment 3, the random wind field, is set up to show "
                f"exactly this)."
            )
            # the sponge layer does not help experiment 3, whose noise fills
            # the whole atmosphere, so the hint would only mislead there
            if not global_const.LSPONGE and global_const.IEXP != 3:
                cause += (
                    " Waves can also be reflected at the model top and grow "
                    "there; the sponge layer (LSPONGE=True) absorbs them."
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
        # about ten progress lines per run, independent of the output
        # interval; call after the output of step n has been written
        if (n + 1) % nprint == 0 or n == nt - 1:
            print(
                f"Progress: step {n + 1} of {nt} "
                f"({(n + 1) * global_const.DT / 60:g} of "
                f"{nt * global_const.DT / 60:g} model minutes), "
                f"{global_int.ntout + 1} of {n_out} outputs written"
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
    #     the past time level starts as a copy of the initial state (the
    #     diffusion term is computed from it)
    #
    ga.psa[:, :] = ga.ps
    ga.ua[:, :, :] = ga.u
    ga.va[:, :, :] = ga.v
    ga.ta[:, :, :] = ga.t
    #
    #     calculate trend
    #
    trend.trend()
    #
    #     init output
    #
    output.init_output(n_out=n_out)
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

        if nout == 1:
            global_int.ntout += 1
            output.fill_output()
        progress(n)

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
            asselin_filter()
            rotate_time_levels()
            #
            #       apply boundary conditions
            #
            boundary_conditions.boundary_conditions()
            check_stable(n)

            global_int.ti = global_int.ti + global_const.DT

            if (n + 1) % nout == 0:
                global_int.ntout += 1
                output.fill_output()
            progress(n)
    finally:
        # also on errors, so the output written so far is complete and
        # readable
        output.close()


if __name__ == "__main__":
    globagrim()
