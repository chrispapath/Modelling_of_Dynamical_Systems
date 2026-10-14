%% Q1.1 - Kinematics %%

clear; clc;

syms thetaL thetaR thetaL_dot thetaR_dot Rm real

% Positions (x & y) 
x = Rm/2 * (thetaL + thetaR);
y = Rm/2 * (thetaL - thetaR);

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

% Matrix form

theta = [thetaL ; thetaR];
theta_dot = [thetaL_dot; thetaR_dot];

position = [x; y];
velocity = [x_dot ; y_dot];

A = Rm /2 * [1 1; 1 -1];

disp('Matrix form for position:')
disp(position == A*theta)

disp('Matrix form for velocity:')
disp(velocity == A*theta_dot)

%% Q1.2 Dynamics