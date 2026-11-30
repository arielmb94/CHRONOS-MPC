function p = wing_parameters()
%WING_PARAMETERS Physical constants for the aeroelastic wing benchmark.
%   p = WING_PARAMETERS() returns a fixed-field structure shared by the
%   one-stage coefficient function and online coefficient updates. Angles
%   are in rad, lengths in m, mass in kg, and airspeed in m/s.

p.a = -0.6847;
p.b = 0.135;
p.m_t = 12.387;
p.m_w = 2.049;
p.x_alpha = (0.0873 - p.b*(1 + p.a))/p.b;
p.I_alpha = p.m_w*p.x_alpha^2*p.b^2 + 0.0517;
p.c_h = 27.43;
p.c_alpha = 0.036;
p.c_Lalpha = 6.28;
p.c_malpha = (0.5 + p.a)*p.c_Lalpha;
p.c_Lbeta = 3.358;
p.c_mbeta = -1.94;
p.rho = 1.225;
p.abar = 0.5 - p.a;
p.k_h_linear = 2844;
p.k_h_quadratic = 0.9;
p.k_alpha_linear = 2.82;
p.k_alpha_1 = -22.1;
p.k_alpha_2 = 1315.5;
p.k_alpha_3 = -8580;
p.k_alpha_4 = 17289.7;
end
