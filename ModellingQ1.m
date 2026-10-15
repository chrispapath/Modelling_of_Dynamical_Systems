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

%% Q1.2 Dynamics