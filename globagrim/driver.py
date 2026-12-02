from numba import njit  # type: ignore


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

    nt = init.num_time_steps()
    nout = output_every(global_const.output_int, global_const.DT)
    # progress is reported about ten times per run (and on the last step)
    nprint = max(1, nt // 10)

    print("Number of longitudes: ", global_const.NJ)
    print("Number of latitudes: ", global_const.NK)
    print("Number of model time steps: ", nt)
    print("Output every ", nout, " model time steps")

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
    ga.psa[:, :] = ga.ps
    ga.ua[:, :, :] = ga.u
    ga.va[:, :, :] = ga.v
    ga.ta[:, :, :] = ga.t
    time_step(global_const.DT)
    rotate_time_levels()
    n = 0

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
        progress(n)

        global_int.ti = global_int.ti + global_const.DT

        if (n + 1) % nout == 0:
            global_int.ntout += 1
            output.fill_output()

    output.close()


if __name__ == "__main__":
    globagrim()
