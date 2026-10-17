%% Q1.1 - Kinematics %%

clear; clc;

syms thetaL thetaR thetaL_dot thetaR_dot r_m real

% Positions (x & y) 
x = r_m/2 * (thetaL + thetaR);
y = r_m/2 * (thetaL - thetaR);

% Velocity (x_dot & y_dot)

x_dot = diff(x, thetaL) * thetaL_dot + diff(x, thetaR) * thetaR_dot;
y_dot = diff(y, thetaL) * thetaL_dot + diff(y, thetaR) * thetaR_dot;

disp('x(thetaL, thetaR) = ')
pretty(x)

disp('y(thetaL, thetaR) = ')
pretty(y)

disp('x_dot(thetaL_dot, thetaR_dot) = ')
pretty(x_dot)

disp('y_dot(thetaL_dot, thetaR_dot) = ')
pretty(y_dot)

% Matrix for_m

theta = [thetaL ; thetaR];
theta_dot = [thetaL_dot; thetaR_dot];

position = [x; y];
velocity = [x_dot ; y_dot];

A = r_m /2 * [1 1; 1 -1];

disp('Matrix for_m for position:')
disp(position == A*theta)

disp('Matrix for_m for velocity:')
disp(velocity == A*theta_dot)


%% Q1.2 - Dynamics %%
syms thetaL_ddot thetaR_ddot i_mL i_mR i_mL_dot i_mR_dot u_mL u_mR real
syms J_m m mu_lx mu_ly mu_r K_m L_m R_m real

% Kinetic Energy (K) & Potential Energy (P)
K_rot = 1/2 * J_m * (thetaL_dot^2 + thetaR_dot^2);
K_trans = 1/2 * m * (x_dot^2 + y_dot^2);
K = simplify(K_rot + K_trans);
P = 0;

% Lagrangian (L)
L = K - P;
disp('L(thetaL, thetaR, thetaL_dot, thetaR_dot) = ')
pretty(L)

% Dissipation Function (D)
D_linear = mu_lx * x_dot^2 + mu_ly * y_dot^2;
D_rolling = 1/2 * mu_r * (2*(r_m*thetaL_dot)^2 + 2*(r_m*thetaR_dot)^2 + 4*x_dot^2);
D = simplify(D_linear + D_rolling);
disp('D(thetaL_dot, thetaR_dot) = ')
pretty(D)

% Euler-Lagrange Derivatives for Left Motor (thetaL)
dL_dthetaL = diff(L, thetaL);
dL_dthetaL_dot = diff(L, thetaL_dot);
ddt_dL_dthetaL_dot = diff(dL_dthetaL_dot, thetaL_dot)*thetaL_ddot + ...
    diff(dL_dthetaL_dot, thetaR_dot)*thetaR_ddot;
dD_dthetaL_dot = simplify(diff(D, thetaL_dot));

% Euler-Lagrange Derivatives for Right Motor (thetaR)
dL_dthetaR = diff(L, thetaR);
dL_dthetaR_dot = diff(L, thetaR_dot);
ddt_dL_dthetaR_dot = diff(dL_dthetaR_dot, thetaL_dot)*thetaL_ddot + ...
    diff(dL_dthetaR_dot, thetaR_dot)*thetaR_ddot;
dD_dthetaR_dot = simplify(diff(D, thetaR_dot));

% Mechanical Equations of Motion (tau_m = K_m * i_m)
tau_mL = K_m * i_mL;
tau_mR = K_m * i_mR;

eq_mech_L = ddt_dL_dthetaL_dot - dL_dthetaL + dD_dthetaL_dot == tau_mL;
eq_mech_R = ddt_dL_dthetaR_dot - dL_dthetaR + dD_dthetaR_dot == tau_mR;

% Solve for Angular Accelerations (thetaL_ddot & thetaR_ddot)
thetaL_ddot_expr = simplify(solve(eq_mech_L, thetaL_ddot));
thetaR_ddot_expr = simplify(solve(eq_mech_R, thetaR_ddot));

disp('thetaL_ddot = ')
pretty(thetaL_ddot_expr)
disp('thetaR_ddot = ')
pretty(thetaR_ddot_expr)

% DC Motor Electrical Circuit Equations (KVL)
eq_elec_L = L_m * i_mL_dot + R_m * i_mL + K_m * thetaL_dot == u_mL;
eq_elec_R = L_m * i_mR_dot + R_m * i_mR + K_m * thetaR_dot == u_mR;

% Solve for Current Derivatives (i_mL_dot & i_mR_dot)
i_mL_dot_expr = simplify(solve(eq_elec_L, i_mL_dot));
i_mR_dot_expr = simplify(solve(eq_elec_R, i_mR_dot));

disp('i_mL_dot = ')
pretty(i_mL_dot_expr)
disp('i_mR_dot = ')
pretty(i_mR_dot_expr)

% State-Space Representation (x_state_dot = A_ss * x_state + B_ss * u_input)
x_state = [thetaL; thetaR; thetaL_dot; thetaR_dot; i_mL; i_mR];
u_input = [u_mL; u_mR];

f_x_u = [thetaL_dot; 
    thetaR_dot; 
    thetaL_ddot_expr; 
    thetaR_ddot_expr; 
    i_mL_dot_expr; 
    i_mR_dot_expr];

A_ss = simplify(jacobian(f_x_u, x_state));
B_ss = simplify(jacobian(f_x_u, u_input));

disp('State-Space Matrix A_ss = ')
pretty(A_ss)
disp('State-Space Matrix B_ss = ')
pretty(B_ss)