from numba import njit  # type: ignore

from .variables import global_const, global_array


@njit(cache=True)
def _apply(NJ, NK, ps, phis, u, v, t):
    #
    # poles
    #
    for j in range(0, NJ + 1):
        joppos = j + NJ // 2
        if joppos > NJ:
            joppos = joppos - NJ
        ps[j, 0] = ps[joppos, 1]
        ps[j, NK + 1] = ps[joppos, NK]
        phis[j, 0] = phis[joppos, 1]
        phis[j, NK + 1] = phis[joppos, NK]
        for l in range(u.shape[2]):
            u[j, 0, l] = -u[joppos, 1, l]
            u[j, NK + 1, l] = -u[joppos, NK, l]
            v[j, 0, l] = -v[joppos, 1, l]
            v[j, NK + 1, l] = -v[joppos, NK, l]
            t[j, 0, l] = t[joppos, 1, l]
            t[j, NK + 1, l] = t[joppos, NK, l]

    #
    # east/west
    #
    for k in range(0, NK + 2):
        ps[0, k] = ps[NJ, k]
        ps[NJ + 1, k] = ps[1, k]
        phis[0, k] = phis[NJ, k]
        phis[NJ + 1, k] = phis[1, k]
        for l in range(u.shape[2]):
            u[0, k, l] = u[NJ, k, l]
            u[NJ + 1, k, l] = u[1, k, l]
            v[0, k, l] = v[NJ, k, l]
            v[NJ + 1, k, l] = v[1, k, l]
            t[0, k, l] = t[NJ, k, l]
            t[NJ + 1, k, l] = t[1, k, l]


def boundary_conditions():
    _apply(
        global_const.NJ,
        global_const.NK,
        global_array.ps,
        global_array.phis,
        global_array.u,
        global_array.v,
        global_array.t,
    )


#########################


if __name__ == "__main__":
    import grid

    grid.grid()

    import init

    init.init_case()

    boundary_conditions()
