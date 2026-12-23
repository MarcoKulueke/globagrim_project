import os

import numpy as np
import xarray as xr

from .variables import global_array, global_const


def num_time_steps():
    # derived from global_const.TF/DT, so it must be recomputed on every
    # run rather than cached at import time (TF/DT can change between
    # model.run() calls in the same session)
    return int(global_const.TF * 3600 / global_const.DT + 0.5)


#
# define cases
#

# Case 1: Initial low pressure system
def low_pressure_system(phic=global_const.pi / 4):
    delp = 1000
    for k in range(1, global_const.NK + 1):
        for j in range(1, global_const.NJ + 1):
            global_array.ps[j, k] = -delp * np.exp(
                -(
                    (global_array.flam[j] - global_const.pi) ** 2
                    + (global_array.phi[k] - phic)
                    ** 2
                )
                / 0.05
            )


# Case 2: Stream over an isolated montain (Williamson test similation)
def montain_flow():
    u0 = 20.0
    phis0 = global_const.G * 2000.0
    flamc = 3.0 * global_const.pi / 2.0
    phic = global_const.pi / 6.0
    distm = global_const.pi / 9.0
    for k in range(1, global_const.NK + 1):
        for j in range(1, global_const.NJ + 1):
            dist = np.sqrt(
                (global_array.flam[j] - flamc) ** 2 + (global_array.phi[k] - phic) ** 2
            )
            if dist < distm:
                global_array.phis[j, k] = phis0 * (1.0 - dist / distm)
            else:
                global_array.phis[j, k] = 0.0
            global_array.ps[j, k] = (
                -global_const.RHOS * global_array.phis[j, k]
                - global_const.RHOS
                * u0
                * global_const.RE
                / 2.0
                * (2.0 * global_const.OM + u0 / global_const.RE)
                * global_array.sn[k] ** 2
            )
            global_array.u[j, k, :] = (
                (global_array.ps[j, k] + global_const.PS0) * u0 * global_array.cs[k]
            )
    #
    #     Vorgabe einer Temperaturanomalie
    #
    for k in range(1, global_const.NK + 1):
        for j in range(1, global_const.NJ + 1):
            dist = np.sqrt(
                (global_array.flam[j] - flamc) ** 2
                + (global_array.phi[k] - 1.0 * phic) ** 2
            )
            if dist < distm:
                global_array.t[j, k, :] = 1.0 - dist / distm
            else:
                global_array.t[j, k, :] = 0.0
            global_array.t[j, k, :] = (
                global_array.ps[j, k] + global_const.PS0
            ) * global_array.t[j, k, :]


# Case 3: Random wind field
def random():
    global_array.u[:] = (
        np.random.uniform(
            low=-1.0,
            high=1.0,
            size=(global_const.NJ + 2, global_const.NK + 2, global_const.NL),
        )
        * 30
        * global_const.PS0
    )
    global_array.v[:] = (
        np.random.uniform(
            low=-1.0,
            high=1.0,
            size=(global_const.NJ + 2, global_const.NK + 2, global_const.NL),
        )
        * 30
        * global_const.PS0
    )


# Case 4: Pressure pulse travelling around the globe
def pressure_pulse():
    # A small, sharp high pressure anomaly - like the pressure wave of the
    # 2022 Hunga Tonga volcanic eruption, which was measured circling the
    # Earth several times. It spreads as a ring at the speed of the fastest
    # waves in the model, reaches the opposite side of the globe after about
    # 20 hours and comes back after about 40 hours. (The real wave, at about
    # 310 m/s, took 18 hours to the antipode.)
    delp = 300.0  # Pa
    flamc = np.deg2rad(360.0 - 175.4)  # Hunga Tonga: 175.4 W
    phic = np.deg2rad(-20.5)  # 20.5 S
    width = np.deg2rad(6.0)  # angular radius at which the pulse drops to 1/e
    for k in range(1, global_const.NK + 1):
        for j in range(1, global_const.NJ + 1):
            # great-circle angle between the grid point and the pulse centre
            cos_dist = np.sin(phic) * global_array.sn[k] + np.cos(phic) * global_array.cs[
                k
            ] * np.cos(global_array.flam[j] - flamc)
            dist = np.arccos(np.clip(cos_dist, -1.0, 1.0))
            global_array.ps[j, k] = delp * np.exp(-((dist / width) ** 2))


# Case 5: The low pressure system of case 1 on a non-rotating Earth
def low_pressure_system_no_rotation():
    # Same low as case 1, but with the Coriolis force switched off (the
    # Coriolis parameter f, set up in grid(), is zeroed). With rotation, the
    # air starts to circle the low and holds part of it in place for days
    # (geostrophic adjustment); without it, nothing holds the low, and it
    # disappears within a few hours as gravity waves.
    low_pressure_system()
    global_array.f[:] = 0.0


# Case 6: Balanced westerly flow (case 2 without the mountain)
def balanced_flow():
    # A westerly flow u = u0 * cos(latitude) with a surface pressure field
    # in exact gradient-wind balance with it (for the model's equations,
    # with a uniform temperature T0). In theory nothing changes over time,
    # so any change you see is numerical error of the model.
    u0 = 20.0
    a = global_const.RE
    c = a / (global_const.RD * global_const.T0) * (global_const.OM + u0 / (2.0 * a)) * u0
    for k in range(1, global_const.NK + 1):
        # balance: d ln(psg) / d phi = -2 c sin(phi) cos(phi)
        psg = global_const.PS0 * np.exp(-c * global_array.sn[k] ** 2)
        for j in range(1, global_const.NJ + 1):
            global_array.ps[j, k] = psg - global_const.PS0
            global_array.u[j, k, :] = psg * u0 * global_array.cs[k]


def earth_topography():
    """Elevation of the Earth's surface on the model grid, in metres.

    Returns an array (NJ, NK) without the boundary rows. The data
    (data/topography.nc) has a resolution of 2.5 degrees. Each model grid
    cell gets the mean elevation over its area: a single value from its
    centre could hit a peak or a valley by chance on coarse grids. Grids
    finer than 2.5 degrees get a smooth interpolation, not more detail.
    """
    with xr.open_dataset(os.path.join(os.path.dirname(__file__), "data", "topography.nc")) as ds:
        elevation = ds["elevation"].values.astype(float)  # (lat, lon)
        lat = ds["lat"].values.astype(float)
        lon = ds["lon"].values.astype(float)
    # repeat the first meridian at 360 degrees, to interpolate across it
    lon = np.append(lon, 360.0)
    elevation = np.hstack([elevation, elevation[:, :1]])

    NJ, NK = global_const.NJ, global_const.NK
    dlam, dphi = 360.0 / NJ, 180.0 / NK
    n = 2 * int(np.ceil(max(dlam, dphi) / 2.5))  # sample points per cell and direction
    offsets = (np.arange(n) + 0.5) / n - 0.5
    mean = np.zeros((NJ, NK))
    for dx in offsets:
        x = (global_array.flam_deg[1 : NJ + 1] + dx * dlam) % 360.0
        i = np.clip(np.searchsorted(lon, x, side="right") - 1, 0, len(lon) - 2)
        wx = ((x - lon[i]) / (lon[i + 1] - lon[i]))[:, None]
        for dy in offsets:
            y = global_array.phi_deg[1 : NK + 1] + dy * dphi
            m = np.clip(np.searchsorted(lat, y, side="right") - 1, 0, len(lat) - 2)
            wy = ((y - lat[m]) / (lat[m + 1] - lat[m]))[None, :]
            # bilinear interpolation between the four surrounding data points
            mean += (
                (1 - wx) * (1 - wy) * elevation[np.ix_(m, i)].T
                + wx * (1 - wy) * elevation[np.ix_(m, i + 1)].T
                + (1 - wx) * wy * elevation[np.ix_(m + 1, i)].T
                + wx * wy * elevation[np.ix_(m + 1, i + 1)].T
            )
    return mean / n**2


# Case 7: Balanced westerly flow over the Earth's real topography
def flow_over_topography(u0=20.0):
    # The flow of case 6, but with mountains in its way. The air is thinner
    # above high ground: with the uniform temperature T0, the surface
    # pressure falls with the elevation as exp(-phis / (RD * T0)). So
    # without wind (u0 = 0) nothing would happen, and everything that does
    # happen comes from the wind being deflected by the terrain.
    a = global_const.RE
    RT = global_const.RD * global_const.T0
    c = a / RT * (global_const.OM + u0 / (2.0 * a)) * u0
    NJ, NK = global_const.NJ, global_const.NK
    global_array.phis[1 : NJ + 1, 1 : NK + 1] = global_const.G * earth_topography()
    for k in range(1, NK + 1):
        for j in range(1, NJ + 1):
            psg = global_const.PS0 * np.exp(
                -c * global_array.sn[k] ** 2 - global_array.phis[j, k] / RT
            )
            global_array.ps[j, k] = psg - global_const.PS0
            global_array.u[j, k, :] = psg * u0 * global_array.cs[k]


#
# initialize case according to selection
#
EXPERIMENTS = {
    1: ("low pressure system over the Pacific", low_pressure_system),
    2: ("flow over an isolated mountain in North America", montain_flow),
    3: ("random wind field (becomes unstable on purpose)", random),
    4: ("pressure pulse travelling around the globe (Hunga Tonga)", pressure_pulse),
    5: ("low pressure system on a non-rotating Earth (compare with 1)", low_pressure_system_no_rotation),
    6: ("balanced westerly flow (2 without the mountain)", balanced_flow),
    7: ("westerly flow over the Earth's real topography (6 with mountains)", flow_over_topography),
}


def init_case():
    EXPERIMENTS[global_const.IEXP][1]()


###############################################


if __name__ == "__main__":
    import grid

    grid.grid()
    init_case()
