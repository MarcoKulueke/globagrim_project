"""Time step limits of the model (the CFL criterion).

The leapfrog scheme is only stable if no signal travels further than one
grid cell per time step. The fastest signals in the model are gravity
waves, which move at roughly 300 m/s (including the wind that carries
them). The narrowest grid cells are the ones next to the poles, where the
circles of longitude converge, so they set the limit:

    DT  <  smallest grid spacing / 300 m/s

Halving the grid spacing therefore also halves the largest stable time
step - and makes the model about eight times as expensive to run.

Horizontal diffusion (``LDIFF``) brings a second limit: in one time step,
diffusion must not smooth over more than about one grid cell. Its limit
shrinks with the *square* of the grid spacing, so on fine grids it becomes
the stricter one:

    DT  <  1 / (4 * FKD * (1 / dx_min**2 + 1 / dy**2))
"""
import numpy as np

from .constants import global_const

# fastest signal speed assumed for the stability estimate, in m/s
MAX_SIGNAL_SPEED = 300.0

# share of the estimated limit used when the time step is chosen
# automatically, as a safety margin
SAFETY_FACTOR = 0.8

# automatically chosen time steps are rounded down to one of these values
# (all divide an hour evenly, so output intervals in hours line up with
# whole time steps)
NICE_TIME_STEPS = (
    1, 2, 3, 5, 6, 10, 12, 15, 20, 30, 45, 60, 90, 120, 180, 300, 600, 900,
    1200, 1800, 3600,
)


def min_grid_spacing(NJ, NK):
    """Smallest distance between neighbouring grid points, in metres.

    That is the zonal spacing in the grid row closest to a pole (or the
    meridional spacing, if that is smaller).
    """
    dphi = np.pi / NK
    phi_polar_row = -np.pi / 2 + 0.5 * dphi
    dx_min = global_const.RE * np.cos(phi_polar_row) * 2 * np.pi / NJ
    dy = global_const.RE * dphi
    return min(dx_min, dy)


def diffusion_dt_limit(NJ, NK, FKD):
    """Largest stable time step for horizontal diffusion, in seconds.

    The diffusion term is taken from the previous time level, so over the
    leapfrog step of 2 * DT it acts like a forward (Euler) step, which is
    stable for 2 * DT * FKD * (4 / dx**2 + 4 / dy**2) <= 2.
    """
    dphi = np.pi / NK
    dx_min = global_const.RE * np.cos(-np.pi / 2 + 0.5 * dphi) * 2 * np.pi / NJ
    dy = global_const.RE * dphi
    return 1.0 / (4.0 * FKD * (1.0 / dx_min**2 + 1.0 / dy**2))


def max_stable_dt(NJ, NK, FKD=None):
    """Estimated largest stable time step for this grid, in seconds.

    With a diffusion coefficient ``FKD`` (diffusion switched on), the
    diffusion limit is taken into account too.
    """
    limit = min_grid_spacing(NJ, NK) / MAX_SIGNAL_SPEED
    if FKD:
        limit = min(limit, diffusion_dt_limit(NJ, NK, FKD))
    return limit


def auto_dt(NJ, NK, FKD=None):
    """Time step chosen for this grid when ``DT="auto"``, in seconds.

    The largest value of :data:`NICE_TIME_STEPS` below
    ``SAFETY_FACTOR * max_stable_dt``; for grids so fine that this is under
    a second, the unrounded value.
    """
    target = SAFETY_FACTOR * max_stable_dt(NJ, NK, FKD)
    nice = [dt for dt in NICE_TIME_STEPS if dt <= target]
    return float(nice[-1]) if nice else target


class ModelInstabilityError(RuntimeError):
    """Raised when the model state becomes NaN, infinite or unphysical."""
