"""Time step limits of the model (the CFL criterion).

The leapfrog scheme is only stable if no signal travels further than one
grid cell per time step. The fastest signals in the model are gravity
waves, which move at roughly 300 m/s (including the wind that carries
them). The narrowest grid cells are the ones next to the poles, where the
circles of longitude converge, so they set the limit:

    DT  <  smallest grid spacing / 300 m/s

Halving the grid spacing therefore also halves the largest stable time
step - and makes the model about eight times as expensive to run.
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


def max_stable_dt(NJ, NK):
    """Estimated largest stable time step for this grid, in seconds."""
    return min_grid_spacing(NJ, NK) / MAX_SIGNAL_SPEED


def auto_dt(NJ, NK):
    """Time step chosen for this grid when ``DT="auto"``, in seconds.

    The largest value of :data:`NICE_TIME_STEPS` below
    ``SAFETY_FACTOR * max_stable_dt``; for grids so fine that this is under
    a second, the unrounded value.
    """
    target = SAFETY_FACTOR * max_stable_dt(NJ, NK)
    nice = [dt for dt in NICE_TIME_STEPS if dt <= target]
    return float(nice[-1]) if nice else target


class ModelInstabilityError(RuntimeError):
    """Raised when the model state becomes NaN, infinite or unphysical."""
