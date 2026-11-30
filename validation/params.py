"""Paper parameters (Acikmese & Ploen 2007). Must match params.m on the MATLAB side."""
import numpy as np

g = np.array([-3.7114, 0.0, 0.0])   # Mars gravity [m/s^2], axis 1 points up
m_wet = 1905.0                      # initial mass [kg]
m_dry = 1505.0                      # dry mass [kg]
Isp = 225.0                         # specific impulse [s]
ge = 9.807                          # Earth gravity used in Isp [m/s^2]
n_thrusters = 6
T_bar = 3100.0                      # max thrust of one thruster [N]
T1 = 0.3 * T_bar                    # min thrust per thruster [N]
T2 = 0.8 * T_bar                    # max thrust per thruster [N]
phi = np.deg2rad(27.0)              # cant angle

rho1 = n_thrusters * T1 * np.cos(phi)    # min net thrust ~ 4972 N
rho2 = n_thrusters * T2 * np.cos(phi)    # max net thrust ~ 13258 N
alpha = 1.0 / (Isp * ge * np.cos(phi))   # fuel rate ~ 5.09e-4 s/m

# Results reported in the paper: case -> (tf* [s], fuel [kg])
PAPER = {
    "A": (72.0, 387.9),
    "B": (75.0, 390.4),
    "C": (81.0, 399.5),
    "D": (69.0, 293.6),
    "E": (78.0, 303.0),
}
