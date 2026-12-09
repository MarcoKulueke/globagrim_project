import numpy as np
import os


class GLOBAL_CONST:
    pi = np.arctan(1.0) * 4.0
    NJ = 144  # west-east / number of circles of longitude
    NK = 72  # north-south / number of circles of latitude
    NL = 20  # number of SIGMA-surfaces
    DT = 15.0  # time step in SECONDS actually used (set from DT_setting at the start of each run)
    DT_setting = "auto"  # DT parameter of model.run(): "auto" or a time step in seconds
    TF = 0.25  # total integration time in HOURS (a full physical run is ~240.0 hours)
    PS0 = 100000.0  # reference pressure experiment 1
    RE = 6.371e6  # earth radius
    RHOS = 1.3  # mean air density at surface
    OM = 7.292e-5  # angular velocity of earth
    G = 9.81  # m/s2
    RD = 287.0  # specific gas constant
    CP = 1005.0  # specific heat capacity
    FKAP = RD / CP  # heat capacity ratio
    T0 = 250.0  # reference temperature
    IEXP = 1  # experiment number
    LDIFF = False  # switch for horizontal diffusion of wind and temperature
    FKD = 2.0e5  # horizontal diffusion coefficient in m2/s, used if LDIFF
    LFIL = False  # switch for the Robert-Asselin time filter
    NTFIL = 0.0  # hours from the start during which the filter is applied, if LFIL (0: whole run)
    FILC = 0.05  # Robert-Asselin filter coefficient
    LSPONGE = False  # switch for the sponge layer (damping) at the model top
    TSPONGE = 3.0  # damping time at the top model level in hours, used if LSPONGE
    SPONGE_BASE = 0.2  # sigma level where the sponge layer ends (no damping below)
    LFRIC = False  # switch for surface friction (drag in the boundary layer)
    TFRIC = 24.0  # damping time of the wind at the ground in hours, used if LFRIC
    FRIC_TOP = 0.7  # sigma level of the top of the boundary layer (no friction above)
    #
    output_path = os.path.join("output.nc")
    output_int = 0 # output intervall in hours
    ndmon = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]

global_const = GLOBAL_CONST()