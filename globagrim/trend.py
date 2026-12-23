import numpy as np
from .variables import global_const, global_int, global_array
from numba import njit, prange # type: ignore

#                             #
# Berechnen der Zeittendenzen #
#                             #

# Parallelization pattern used by every kernel below: the outer loop over
# longitude (j) is a `prange`, so numba splits it across threads once per
# kernel call; the latitude (k) and level (l) loops run serially inside each
# thread, with `l` innermost because it is the contiguous axis of the
# (NJ + 2, NK + 2, NL) arrays. Writing the level loop out explicitly (instead
# of `a[j, k, :] = ...` slice expressions) matters: with parallel=True numba
# parallelizes every array expression on its own, so a slice expression
# inside the j/k loops would start the thread pool and allocate temporaries
# once per grid point.
#
# cache=True stores the compiled kernels on disk (in __pycache__), so only
# the first run after installing or changing this file pays the ~10 s of
# compilation, not every new Python session.

@njit(parallel=True, fastmath=True, cache=True)
def true_wind_and_abs_ps(NK, NJ, psg, ps, PS0, uw, u, vw, v, tw, t):
    #
    # calculation of true wind component and absolute surface pressure
    #
    NL = u.shape[2]
    for j in prange(0, NJ + 2):
        for k in range(0, NK + 2):
            psg[j, k] = ps[j, k] + PS0
            for l in range(NL):
                uw[j, k, l] = u[j, k, l] / psg[j, k]
                vw[j, k, l] = v[j, k, l] / psg[j, k]
                tw[j, k, l] = t[j, k, l] / psg[j, k]

@njit(parallel=True, fastmath=True, cache=True)
def geopential(gp, NL, phis, RD, tw, alp):
    #
    # calculation of geopotential with hydrostatic equation
    #
    for j in prange(gp.shape[0]):
        for k in range(gp.shape[1]):
            gp[j, k, NL - 1] = (
                phis[j, k]
                + RD
                * tw[j, k, NL - 1]
                * alp[NL - 1]
            )
            for l in range(NL - 2, -1, -1):
                gp[j, k, l] = (
                    gp[j, k, l + 1]
                    + RD
                    * (tw[j, k, l] + tw[j, k, l + 1])
                    * alp[l]
                )

@njit(parallel=True, fastmath=True, cache=True)
def zonal_pressure_gradient_force(NK, NJ, apx, RD, tw, T0, dx, psg, gp):
    #
    # zonal pressure gradient force
    #
    # Over sloping ground this is the small difference of two large terms:
    # the surface pressure falls uphill while the geopotential rises. Air at
    # rest only stays at rest if they cancel. The pressure falls
    # exponentially with height, so its gradient is computed from the
    # logarithm, psg * d(ln psg)/dx: then the two terms cancel exactly for a
    # uniform temperature, however steep the slope. With d(psg)/dx instead,
    # the error drives strong artificial winds over high mountains.
    #
    NL = apx.shape[2]
    for j in prange(1, NJ + 1):
        for k in range(1, NK + 1):
            dps = psg[j, k] * np.log(psg[j + 1, k] / psg[j - 1, k])
            for l in range(NL):
                apx[j, k, l] = (
                    -RD
                    * (tw[j, k, l] + T0)
                    * dps
                    / dx[k]
                    / 2.0
                    - psg[j, k]
                    * (gp[j + 1, k, l] - gp[j - 1, k, l])
                    / dx[k]
                    / 2.0
                )

@njit(parallel=True, fastmath=True, cache=True)
def meridional_pressure_gradient_force(NK, NJ, apy, RD, tw, T0, dy, psg, gp):
    #
    # meridional pressure gradient force (see the zonal one)
    #
    NL = apy.shape[2]
    for j in prange(1, NJ + 1):
        for k in range(1, NK + 1):
            dps = psg[j, k] * np.log(psg[j, k + 1] / psg[j, k - 1])
            for l in range(NL):
                apy[j, k, l] = (
                    -RD
                    * (tw[j, k, l] + T0)
                    * dps
                    / dy
                    / 2.0
                    - psg[j, k]
                    * (gp[j, k + 1, l] - gp[j, k - 1, l])
                    / dy
                    / 2.0
                )

@njit(parallel=True, fastmath=True, cache=True)
def corioles_and_centrifugal_force(NK, NJ, acx, f, uw, sn, cs, RE, v, acy, u):
    #
    # coriolis and centrifugal force
    #
    NL = acx.shape[2]
    for j in prange(1, NJ + 1):
        for k in range(1, NK + 1):
            for l in range(NL):
                acx[j, k, l] = (
                    f[k]
                    + uw[j, k, l]
                    * sn[k]
                    / cs[k]
                    / RE
                ) * v[j, k, l]
                acy[j, k, l] = (
                    -(
                        f[k]
                        + uw[j, k, l]
                        * sn[k]
                        / cs[k]
                        / RE
                    )
                    * u[j, k, l]
                )

@njit(parallel=True, fastmath=True, cache=True)
def div_zonal_impulse(NK, NJ, du, u, uw, dx, v, cs, dy):
    #
    # zonal divergence of momentum
    #
    NL = du.shape[2]
    for j in prange(1, NJ + 1):
        for k in range(1, NK + 1):
            for l in range(NL):
                du[j, k, l] = (
                    (
                        (u[j + 1, k, l] + u[j, k, l])
                        * (uw[j + 1, k, l] + uw[j, k, l])
                        - (u[j, k, l] + u[j - 1, k, l])
                        * (uw[j, k, l] + uw[j - 1, k, l])
                    )
                    / 4.0
                    / dx[k]
                    + (
                        (
                            v[j, k + 1, l] * cs[k + 1]
                            + v[j, k, l] * cs[k]
                        )
                        * (uw[j, k + 1, l] + uw[j, k, l])
                        - (
                            v[j, k, l] * cs[k]
                            + v[j, k - 1, l] * cs[k - 1]
                        )
                        * (uw[j, k, l] + uw[j, k - 1, l])
                    )
                    / 4.0
                    / dy
                    / cs[k]
                )

@njit(parallel=True, fastmath=True, cache=True)
def div_meridional_impulse(NK, NJ, dv, u, vw, dx, v, cs, dy):
    #
    # meridional divergence of momentum
    #
    NL = dv.shape[2]
    for j in prange(1, NJ + 1):
        for k in range(1, NK + 1):
            for l in range(NL):
                dv[j, k, l] = (
                    (
                        (u[j + 1, k, l] + u[j, k, l])
                        * (vw[j + 1, k, l] + vw[j, k, l])
                        - (u[j, k, l] + u[j - 1, k, l])
                        * (vw[j, k, l] + vw[j - 1, k, l])
                    )
                    / 4.0
                    / dx[k]
                    + (
                        (
                            v[j, k + 1, l] * cs[k + 1]
                            + v[j, k, l] * cs[k]
                        )
                        * (vw[j, k + 1, l] + vw[j, k, l])
                        - (
                            v[j, k, l] * cs[k]
                            + v[j, k - 1, l] * cs[k - 1]
                        )
                        * (vw[j, k, l] + vw[j, k - 1, l])
                    )
                    / 4.0
                    / dy
                    / cs[k]
                )

@njit(parallel=True, fastmath=True, cache=True)
def div_temperature_flow(NK, NJ, dvt, u, tw, dx, v, cs, dy):
    #
    # divergence of temperature flow
    #
    NL = dvt.shape[2]
    for j in prange(1, NJ + 1):
        for k in range(1, NK + 1):
            for l in range(NL):
                dvt[j, k, l] = (
                    (
                        (u[j + 1, k, l] + u[j, k, l])
                        * (tw[j + 1, k, l] + tw[j, k, l])
                        - (u[j, k, l] + u[j - 1, k, l])
                        * (tw[j, k, l] + tw[j - 1, k, l])
                    )
                    / 4.0
                    / dx[k]
                    + (
                        (
                            v[j, k + 1, l] * cs[k + 1]
                            + v[j, k, l] * cs[k]
                        )
                        * (tw[j, k + 1, l] + tw[j, k, l])
                        - (
                            v[j, k, l] * cs[k]
                            + v[j, k - 1, l] * cs[k - 1]
                        )
                        * (tw[j, k, l] + tw[j, k - 1, l])
                    )
                    / 4.0
                    / dy
                    / cs[k]
                )

@njit(parallel=True, fastmath=True, cache=True)
def div_weighted_wind(NK, NJ, d, u, dx, v, cs, dy):
    #
    # divergence of mass-wighted wind
    #
    NL = d.shape[2]
    for j in prange(1, NJ + 1):
        for k in range(1, NK + 1):
            for l in range(NL):
                d[j, k, l] = (
                    (u[j + 1, k, l] - u[j - 1, k, l])
                    / 2.0
                    / dx[k]
                    + (
                        v[j, k + 1, l] * cs[k + 1]
                        - v[j, k - 1, l] * cs[k - 1]
                    )
                    / cs[k]
                    / dy
                    / 2.0
                )

@njit(parallel=True, fastmath=True, cache=True)
def sigma_flow(dm, d, dsig, NL):
    #
    # divergence of mass flow between SIGMA=0 and SIGMA=SIGMA[l]
    #
    # dm[l] is the sum over levels 0..l (including the top level 0), so
    # dm[NL - 1] is the divergence of the whole column
    for j in prange(dm.shape[0]):
        for k in range(dm.shape[1]):
            dm[j, k, 0] = d[j, k, 0] * dsig
            for l in range(1, NL):
                dm[j, k, l] = (
                    dm[j, k, l - 1] + d[j, k, l] * dsig
                )

@njit(parallel=True, fastmath=True, cache=True)
def vert_speed_sigma(NL, dsdt, NJ, NK, sigma, psg, dm):
    #
    # calculation of vertial velocity in SIGMA system
    #
    # loop runs through l = NL - 1 (the surface, sigma == 1.0): the formula
    # evaluates to exactly zero there by construction, which is the correct
    # boundary condition, so no separate case is needed for that level
    for j in prange(1, NJ + 1):
        for k in range(1, NK + 1):
            for l in range(0, NL - 1):
                dsdt[j, k, l] = (
                    sigma[l]
                    / psg[j, k]
                    * dm[j, k, NL - 1]
                    - dm[j, k, l]
                    / psg[j, k]
                )

@njit(parallel=True, fastmath=True, cache=True)
def adiabatic_heating(NK, NJ, comp, FKAP, tw, T0, uw, psg, dx, vw, dy, alp, d, NL, dm, dsig):
    #
    # calculation of adiabatic compression heat
    #
    for j in prange(1, NJ + 1):
        for k in range(1, NK + 1):
            # surface pressure differences as in the pressure gradient force
            dps_x = psg[j, k] * np.log(psg[j + 1, k] / psg[j - 1, k])
            dps_y = psg[j, k] * np.log(psg[j, k + 1] / psg[j, k - 1])
            for l in range(NL):
                comp[j, k, l] = (
                    FKAP
                    * (tw[j, k, l] + T0)
                    * (
                        uw[j, k, l]
                        * dps_x
                        / dx[k]
                        / 2.0
                        + vw[j, k, l]
                        * dps_y
                        / dy
                        / 2.0
                    )
                )

            # top level: no mass flux from above
            comp[j, k, 0] = (
                comp[j, k, 0]
                - FKAP
                * (
                    tw[j, k, 0]
                    + T0
                )
                * alp[0]
                * d[j, k, 0]
            )
            for l in range(1, NL):
                comp[j, k, l] = comp[j, k, l] - FKAP * (
                    tw[j, k, l]
                    + T0
                ) * (
                    alp[l]
                    * d[j, k, l]
                    + (alp[l] + alp[l - 1])
                    * dm[j, k, l - 1]
                    / dsig
                )

@njit(parallel=True, fastmath=True, cache=True)
def div_vert_advection(NL, vdivu, NJ, NK, dsdt, u, vdivv, v, vdivt, t, dsig):
    #
    # calculation of divergence of vertical advective flow
    #
    # dsdt[l] is the vertical velocity (d sigma / dt) at the interface below
    # level l. Each level exchanges u, v, t with its neighbours through the
    # interfaces above and below it; there is no flow through the model top
    # (above level 0) or through the ground (below level NL - 1).
    #
    for j in prange(1, NJ + 1):
        for k in range(1, NK + 1):
            for l in range(NL):
                if l < NL - 1:
                    w_below = dsdt[j, k, l]
                    ub = (u[j, k, l + 1] + u[j, k, l]) / 2.0
                    vb = (v[j, k, l + 1] + v[j, k, l]) / 2.0
                    tb = (t[j, k, l + 1] + t[j, k, l]) / 2.0
                else:
                    w_below = 0.0
                    ub = 0.0
                    vb = 0.0
                    tb = 0.0
                if l > 0:
                    w_above = dsdt[j, k, l - 1]
                    ua = (u[j, k, l] + u[j, k, l - 1]) / 2.0
                    va = (v[j, k, l] + v[j, k, l - 1]) / 2.0
                    ta = (t[j, k, l] + t[j, k, l - 1]) / 2.0
                else:
                    w_above = 0.0
                    ua = 0.0
                    va = 0.0
                    ta = 0.0
                vdivu[j, k, l] = (w_below * ub - w_above * ua) / dsig
                vdivv[j, k, l] = (w_below * vb - w_above * va) / dsig
                vdivt[j, k, l] = (w_below * tb - w_above * ta) / dsig

@njit(parallel=True, fastmath=True, cache=True)
def summarize_trends(NK, NJ, ut, acx, apx, du, vdivu, diffu, vt, acy, apy, dv, vdivv, diffv, tt, dvt, comp, vdivt, difft, pst, dm, NL):
    #
    # summarize trends
    #
    for j in prange(1, NJ + 1):
        for k in range(1, NK + 1):
            for l in range(NL):
                ut[j, k, l] = (
                    acx[j, k, l]
                    + apx[j, k, l]
                    - du[j, k, l]
                    - vdivu[j, k, l]
                    + diffu[j, k, l]
                )
                vt[j, k, l] = (
                    acy[j, k, l]
                    + apy[j, k, l]
                    - dv[j, k, l]
                    - vdivv[j, k, l]
                    + diffv[j, k, l]
                )
                tt[j, k, l] = (
                    -dvt[j, k, l]
                    + comp[j, k, l]
                    - vdivt[j, k, l]
                    + difft[j, k, l]
                )
            pst[j, k] = -dm[j, k, NL - 1]


@njit(fastmath=True, cache=True)
def _laplacian(X, ps, PS0, j, k, l, inv_dx2, inv_dy2, cs_k, cs_north, cs_south):
    # spherical Laplacian of the true (not mass-weighted) field X / psg at
    # grid point (j, k, l):
    #   1 / (a cos(phi))^2 d2x/dlambda2 + 1 / (a^2 cos(phi)) d/dphi(cos(phi) dx/dphi)
    # cs_north/cs_south are cos(latitude) half a grid row north/south; at a
    # pole that is 0, so nothing diffuses across the pole
    x = X[j, k, l] / (ps[j, k] + PS0)
    x_e = X[j + 1, k, l] / (ps[j + 1, k] + PS0)
    x_w = X[j - 1, k, l] / (ps[j - 1, k] + PS0)
    x_n = X[j, k + 1, l] / (ps[j, k + 1] + PS0)
    x_s = X[j, k - 1, l] / (ps[j, k - 1] + PS0)
    return (x_e - 2.0 * x + x_w) * inv_dx2 + (
        cs_north * (x_n - x) - cs_south * (x - x_s)
    ) * inv_dy2 / cs_k


@njit(parallel=True, fastmath=True, cache=True)
def horizontal_diffusion(NK, NJ, NL, diffu, diffv, difft, ua, va, ta, psa, PS0, FKD, dx, dy, cs, cs_half):
    #
    # horizontal diffusion of wind and temperature (only if LDIFF is set):
    # FKD * laplacian of the true field, mass-weighted again
    #
    # It is computed from the previous time level (ua, va, ta, psa):
    # diffusion evaluated at the centre time level of the leapfrog scheme
    # is unconditionally unstable, while the lagged form is stable as long
    # as the time step is below the diffusion limit (see stability.py).
    #
    for j in prange(1, NJ + 1):
        for k in range(1, NK + 1):
            p = psa[j, k] + PS0
            inv_dx2 = 1.0 / (dx[k] * dx[k])
            inv_dy2 = 1.0 / (dy * dy)
            cs_k = cs[k]
            cs_north = cs_half[k + 1]
            cs_south = cs_half[k]
            for l in range(NL):
                diffu[j, k, l] = p * FKD * _laplacian(
                    ua, psa, PS0, j, k, l, inv_dx2, inv_dy2, cs_k, cs_north, cs_south
                )
                diffv[j, k, l] = p * FKD * _laplacian(
                    va, psa, PS0, j, k, l, inv_dx2, inv_dy2, cs_k, cs_north, cs_south
                )
                difft[j, k, l] = p * FKD * _laplacian(
                    ta, psa, PS0, j, k, l, inv_dx2, inv_dy2, cs_k, cs_north, cs_south
                )


@njit(parallel=True, fastmath=True, cache=True)
def sponge_layer(NK, NJ, NL, diffu, diffv, difft, ua, va, ta, psa, PS0, rate, add):
    #
    # sponge layer at the model top (only if LSPONGE is set): Rayleigh
    # damping of the deviations of wind and temperature from their zonal
    # mean (the mean around each circle of latitude),
    #   d x / dt = -rate[l] * (x - zonal mean of x)
    # so waves and eddies that reach the top levels are absorbed instead of
    # being reflected back down, while a zonally uniform flow is left alone.
    # rate[l] (1/s) is largest at the top level and falls to zero at the
    # bottom of the sponge; it is 0 for all levels below.
    #
    # Like the diffusion it is computed from the previous time level, which
    # keeps the damping stable with the leapfrog scheme. The result is added
    # to the diffusion terms if add is set, otherwise it replaces them.
    #
    for k in prange(1, NK + 1):
        for l in range(NL):
            r = rate[l]
            if r == 0.0:
                if not add:
                    for j in range(1, NJ + 1):
                        diffu[j, k, l] = 0.0
                        diffv[j, k, l] = 0.0
                        difft[j, k, l] = 0.0
                continue
            # zonal means of the true fields
            mu = 0.0
            mv = 0.0
            mt = 0.0
            for j in range(1, NJ + 1):
                p = psa[j, k] + PS0
                mu += ua[j, k, l] / p
                mv += va[j, k, l] / p
                mt += ta[j, k, l] / p
            mu /= NJ
            mv /= NJ
            mt /= NJ
            for j in range(1, NJ + 1):
                p = psa[j, k] + PS0
                su = -r * (ua[j, k, l] - p * mu)
                sv = -r * (va[j, k, l] - p * mv)
                st = -r * (ta[j, k, l] - p * mt)
                if add:
                    diffu[j, k, l] += su
                    diffv[j, k, l] += sv
                    difft[j, k, l] += st
                else:
                    diffu[j, k, l] = su
                    diffv[j, k, l] = sv
                    difft[j, k, l] = st


@njit(parallel=True, fastmath=True, cache=True)
def surface_friction(NK, NJ, NL, diffu, diffv, ua, va, rate, add):
    #
    # surface friction (only if LFRIC is set): Rayleigh drag of the wind in
    # the boundary layer near the ground,
    #   d u / dt = -rate[l] * u,   d v / dt = -rate[l] * v
    # rate[l] (1/s) is largest at the lowest level and falls to zero at the
    # top of the boundary layer; it is 0 for all levels above. u and v are
    # mass-weighted, which doesn't matter for a drag proportional to the
    # wind. Temperature is not affected.
    #
    # Computed from the previous time level, like diffusion and sponge. The
    # result is added to the terms already in diffu/diffv if add is set,
    # otherwise it replaces them.
    #
    for j in prange(1, NJ + 1):
        for k in range(1, NK + 1):
            for l in range(NL):
                fu = -rate[l] * ua[j, k, l]
                fv = -rate[l] * va[j, k, l]
                if add:
                    diffu[j, k, l] += fu
                    diffv[j, k, l] += fv
                else:
                    diffu[j, k, l] = fu
                    diffv[j, k, l] = fv


def friction_rates(sigmah, TFRIC, FRIC_TOP):
    """Drag rate (1/s) of the surface friction for each model level.

    As in the Held-Suarez benchmark of dry atmospheric models: the rate is
    1 / TFRIC (TFRIC in hours) at the ground (sigma = 1) and falls off
    linearly to zero at the top of the boundary layer, sigma = FRIC_TOP.
    """
    import numpy as np

    sigmah = np.asarray(sigmah)
    s = np.clip((sigmah - FRIC_TOP) / (1.0 - FRIC_TOP), 0.0, 1.0)
    return s / (TFRIC * 3600.0)


def sponge_rates(sigmah, TSPONGE, SPONGE_BASE):
    """Damping rate (1/s) of the sponge layer for each model level.

    The rate is 1 / TSPONGE (TSPONGE in hours) at the top model level and
    falls off as the square of the distance to the sponge's base at
    sigma = SPONGE_BASE, below which it is zero. The gradual increase
    matters: a sudden jump in damping would itself reflect waves.
    """
    import numpy as np

    sigmah = np.asarray(sigmah)
    top = sigmah.min()
    if top >= SPONGE_BASE:  # the sponge lies above the top model level
        return np.zeros_like(sigmah)
    s = np.clip((SPONGE_BASE - sigmah) / (SPONGE_BASE - top), 0.0, 1.0)
    return s**2 / (TSPONGE * 3600.0)


#############################################################

def trend():
    if global_const.LDIFF:
        # cos(latitude) on the half rows between grid rows k-1 and k,
        # k = 0 .. NK + 1; the outermost half rows are the poles
        import numpy as np

        dphi = global_int.dy / global_const.RE
        phi_half = global_array.phi[1] - 0.5 * dphi + dphi * (np.arange(global_const.NK + 2) - 1)
        cs_half = np.cos(phi_half)
        cs_half[1] = 0.0  # south pole
        cs_half[global_const.NK + 1] = 0.0  # north pole
        horizontal_diffusion(global_const.NK, global_const.NJ, global_const.NL, global_array.diffu, global_array.diffv, global_array.difft, global_array.ua, global_array.va, global_array.ta, global_array.psa, global_const.PS0, global_const.FKD, global_array.dx, global_int.dy, global_array.cs, cs_half)
    if global_const.LSPONGE:
        rate = sponge_rates(global_array.sigmah, global_const.TSPONGE, global_const.SPONGE_BASE)
        sponge_layer(global_const.NK, global_const.NJ, global_const.NL, global_array.diffu, global_array.diffv, global_array.difft, global_array.ua, global_array.va, global_array.ta, global_array.psa, global_const.PS0, rate, global_const.LDIFF)
    if global_const.LFRIC:
        rate = friction_rates(global_array.sigmah, global_const.TFRIC, global_const.FRIC_TOP)
        surface_friction(global_const.NK, global_const.NJ, global_const.NL, global_array.diffu, global_array.diffv, global_array.ua, global_array.va, rate, global_const.LDIFF or global_const.LSPONGE)
    true_wind_and_abs_ps(global_const.NK, global_const.NJ, global_array.psg, global_array.ps, global_const.PS0, global_array.uw, global_array.u, global_array.vw, global_array.v, global_array.tw, global_array.t)
    geopential(global_array.gp, global_const.NL, global_array.phis, global_const.RD, global_array.tw, global_array.alp)
    zonal_pressure_gradient_force(global_const.NK, global_const.NJ, global_array.apx, global_const.RD, global_array.tw, global_const.T0, global_array.dx, global_array.psg, global_array.gp)
    meridional_pressure_gradient_force(global_const.NK, global_const.NJ, global_array.apy, global_const.RD, global_array.tw, global_const.T0, global_int.dy, global_array.psg, global_array.gp)
    corioles_and_centrifugal_force(global_const.NK, global_const.NJ, global_array.acx, global_array.f, global_array.uw, global_array.sn, global_array.cs, global_const.RE, global_array.v, global_array.acy, global_array.u)
    div_zonal_impulse(global_const.NK, global_const.NJ, global_array.du, global_array.u, global_array.uw, global_array.dx, global_array.v, global_array.cs, global_int.dy)
    div_meridional_impulse(global_const.NK, global_const.NJ, global_array.dv, global_array.u, global_array.vw, global_array.dx, global_array.v, global_array.cs, global_int.dy)
    div_temperature_flow(global_const.NK, global_const.NJ, global_array.dvt, global_array.u, global_array.tw, global_array.dx, global_array.v, global_array.cs, global_int.dy)
    div_weighted_wind(global_const.NK, global_const.NJ, global_array.d, global_array.u, global_array.dx, global_array.v, global_array.cs, global_int.dy)
    sigma_flow(global_array.dm, global_array.d, global_int.dsig, global_const.NL)
    vert_speed_sigma(global_const.NL, global_array.dsdt, global_const.NJ, global_const.NK, global_array.sigma, global_array.psg, global_array.dm)
    adiabatic_heating(global_const.NK, global_const.NJ, global_array.comp, global_const.FKAP, global_array.tw, global_const.T0, global_array.uw, global_array.psg, global_array.dx, global_array.vw, global_int.dy, global_array.alp, global_array.d, global_const.NL, global_array.dm, global_int.dsig)
    div_vert_advection(global_const.NL, global_array.vdivu, global_const.NJ, global_const.NK, global_array.dsdt, global_array.u, global_array.vdivv, global_array.v, global_array.vdivt, global_array.t, global_int.dsig)
    summarize_trends(global_const.NK, global_const.NJ, global_array.ut, global_array.acx, global_array.apx, global_array.du, global_array.vdivu, global_array.diffu, global_array.vt, global_array.acy, global_array.apy, global_array.dv, global_array.vdivv, global_array.diffv, global_array.tt, global_array.dvt, global_array.comp, global_array.vdivt, global_array.difft, global_array.pst, global_array.dm, global_const.NL)


if __name__ == "__main__":
    import grid

    grid.grid()

    import init

    init.init_case()

    import boundary_conditions

    boundary_conditions.boundary_conditions()

    trend()
