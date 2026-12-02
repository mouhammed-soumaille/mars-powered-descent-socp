function p = params()
% PARAMS Paper parameters (Acikmese & Ploen 2007).
% Must match the Python parameter definition.

p.g = [-3.7114; 0.0; 0.0];     % Mars gravity [m/s^2], axis 1 points up
p.m_wet = 1905.0;              % initial mass [kg]
p.m_dry = 1505.0;              % dry mass [kg]
p.m_fuel = p.m_wet - p.m_dry;  % available fuel [kg]
p.Isp = 225.0;                 % specific impulse [s]
p.ge = 9.807;                  % Earth gravity used in Isp [m/s^2]

p.n_thrusters = 6;
p.T_bar = 3100.0;              % max thrust of one thruster [N]
p.T1 = 0.3 * p.T_bar;          % min thrust per thruster [N]
p.T2 = 0.8 * p.T_bar;          % max thrust per thruster [N]
p.phi = deg2rad(27.0);         % cant angle [rad]

p.rho1 = p.n_thrusters * p.T1 * cos(p.phi);   % min net thrust [N]
p.rho2 = p.n_thrusters * p.T2 * cos(p.phi);   % max net thrust [N]
p.alpha = 1.0 / (p.Isp * p.ge * cos(p.phi));  % fuel consumption rate [s/m]

p.theta_alt_max = deg2rad(86.0);              % glide slope angle bound [rad]

% Results reported in the paper: case -> [tf*, fuel]
p.PAPER.A = [72.0, 387.9];
p.PAPER.B = [75.0, 390.4];
p.PAPER.C = [81.0, 399.5];
p.PAPER.D = [69.0, 293.6];
p.PAPER.E = [78.0, 303.0];
end