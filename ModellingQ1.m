clear; clc; close all;

%% Centralized Numerical Parameters %%
% Numerical values are kept in params, separate from symbolic variables.

% Mechanical
params.J_m = 1.49e-6;       % [DATASHEET] Maxon DC-max 26 S rotor inertia [kg*m^2]
params.K_m = 0.0256;        % [DATASHEET] Maxon motor torque constant [N*m/A]
params.R_m = 2.14;          % [DATASHEET] Maxon motor resistance [Ohm]
params.L_m = 0.278e-3;      % [DATASHEET] Maxon motor inductance [H]
params.U_limit = 24;        % [DATASHEET] Nominal motor voltage [V]
params.I_cont_limit = 1.08; % [DATASHEET] Maximum continuous motor current [A]
params.belt_pitch = 0.002;  % [CHOICE] GT2 belt pitch [m]
params.pulley_teeth = 20;   % [CHOICE] GT2 pulley tooth count [-]
params.r_m = params.pulley_teeth*params.belt_pitch/(2*pi); % [CALCULATED] GT2 pulley pitch radius [m]
params.m = 0.40;            % [ESTIMATE] Moving print-head mass [kg]
params.d_x = 0.25;          % [CHOICE] Print-area width [m]
params.d_y = 0.25;          % [CHOICE] Print-area height [m]
params.mu_lx = 0.012;        % [CALCULATED] X-axis viscous friction [N*s/m]
params.mu_ly = 0.012;        % [CALCULATED] Y-axis viscous friction [N*s/m]
params.mu_r = 0.04;         % [CALCULATED] Viscous rolling friction [N*s/m]

% Nozzle/Thermal
params.heater_voltage = 24; % [DATASHEET] Heater rated voltage [V]
params.heater_power = 40;   % [DATASHEET] E3D V6 heater rated power [W]
params.R_n = params.heater_voltage^2/params.heater_power; % [CALCULATED] Nominal heater resistance [Ohm]
params.L_n = 0.1e-3;        % [ASSUMPTION] Equivalent circuit inductance [H]
params.C_n = 100e-6;        % [ASSUMPTION] Equivalent circuit capacitance [F]
params.C_tn = 12;           % [ESTIMATE] Nozzle thermal capacity [J/K]
params.R_tn = 8;            % [ASSUMPTION] Thermal loss resistance [K/W]
params.T_n_ref = 215 + 273.15; % [LITERATURE-BASED CHOICE] PLA nozzle temperature, 210 degC [K]
params.T_e = 25 + 273.15;   % Room temperature, 25 degC [K]
params.T_b = 60 + 273.15;   % [LITERATURE-BASED CHOICE] PLA bed temperature, 60 degC [K]

% Filament
params.material = 'PLA';   % [CHOICE] Filament material
params.rho = 1240;         % [LITERATURE] PLA density [kg/m^3]
params.c_p = 1400;         % [LITERATURE] PLA specific heat capacity [J/(kg*K)]
params.k = 0.2;           % [LITERATURE] PLA thermal conductivity [W/(m*K)]
params.filament_side = sqrt(0.45e-3 * 0.20e-3); % [m] = 0.30 mm
params.h_air = 10;             % [ASSUMPTION] Air convection [W/(m^2*K)]
params.h_bed = 100;            % [ASSUMPTION] Effective bed contact [W/(m^2*K)]

% Assume deposited PLA starts at the first-layer nozzle setpoint.
params.T_filament_initial = params.T_n_ref; % [K]
%% Q1.1 - Kinematics %%

fprintf('\n==================================================\n');
fprintf('                 Q1.1 - KINEMATICS\n');
fprintf('==================================================\n\n');
syms thetaL thetaR thetaL_dot thetaR_dot r_m real

% Positions (x & y) 
x = r_m/2 * (thetaL + thetaR);
y = r_m/2 * (thetaL - thetaR);

% Velocity (x_dot & y_dot)

x_dot = diff(x, thetaL) * thetaL_dot + diff(x, thetaR) * thetaR_dot;
y_dot = diff(y, thetaL) * thetaL_dot + diff(y, thetaR) * thetaR_dot;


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

fprintf('\n==================================================\n');
fprintf('                  Q1.2 - DYNAMICS\n');
fprintf('==================================================\n\n');
syms thetaL_ddot thetaR_ddot i_mL i_mR i_mL_dot i_mR_dot u_mL u_mR real
syms J_m m mu_lx mu_ly mu_r K_m L_m R_m real

% Kinetic Energy (K) & Potential Energy (P)
K_rot = 1/2 * J_m * (thetaL_dot^2 + thetaR_dot^2);
K_trans = 1/2 * m * (x_dot^2 + y_dot^2);
K = simplify(K_rot + K_trans);
P = 0;

% Lagrangian (L)
L = K - P;


% Dissipation Function (D)
D_linear = mu_lx * x_dot^2 + mu_ly * y_dot^2;
D_rolling = 1/2 * mu_r * (2*(r_m*thetaL_dot)^2 + 2*(r_m*thetaR_dot)^2 + 4*x_dot^2);
D = simplify(D_linear + D_rolling);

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

% DC Motor Electrical Circuit Equations (KVL)
eq_elec_L = L_m * i_mL_dot + R_m * i_mL + K_m * thetaL_dot == u_mL;
eq_elec_R = L_m * i_mR_dot + R_m * i_mR + K_m * thetaR_dot == u_mR;

% Solve for Current Derivatives (i_mL_dot & i_mR_dot)
i_mL_dot_expr = simplify(solve(eq_elec_L, i_mL_dot));
i_mR_dot_expr = simplify(solve(eq_elec_R, i_mR_dot));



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

%% Q1.3 - Decoupled State-Space Representation %%

fprintf('\n==================================================\n');
fprintf('                  Q1.3 - DECOUPLING\n');
fprintf('==================================================\n\n');

% X-axis: [x; x_dot; i_x]
A_x = [
    0, 1, 0;
    0, -2*r_m^2*(mu_lx + 4*mu_r)/(2*J_m + m*r_m^2), ...
        2*r_m*K_m/(2*J_m + m*r_m^2);
    0, -K_m/(r_m*L_m), -R_m/L_m
];

B_x = [0; 0; 1/L_m];

% Y-axis: [y; y_dot; i_y]
A_y = [
    0, 1, 0;
    0, -2*r_m^2*(mu_ly + 2*mu_r)/(2*J_m + m*r_m^2), ...
        2*r_m*K_m/(2*J_m + m*r_m^2);
    0, -K_m/(r_m*L_m), -R_m/L_m
];

B_y = [0; 0; 1/L_m];

% Display final results
disp('X-axis State-Space:')
disp('A_x =')
pretty(A_x)

disp('B_x =')
pretty(B_x)

disp('Y-axis State-Space:')
disp('A_y =')
pretty(A_y)

disp('B_y =')
pretty(B_y)


%% Q1.4 - Trajectory Generation and Simulation %%

fprintf('\n==================================================\n');
fprintf('         Q1.4 - TRAJECTORY SIMULATION\n');
fprintf('==================================================\n\n');

%% 1. Numerical Parameter References


% All physical values and their source classifications are defined above.
J_m_val = params.J_m;
K_m_val = params.K_m;
R_m_val = params.R_m;
L_m_val = params.L_m;
U_limit = params.U_limit;
I_cont_limit = params.I_cont_limit;
belt_pitch = params.belt_pitch;
pulley_teeth = params.pulley_teeth;
r_m_val = params.r_m;
m_val = params.m;
bed_dx = params.d_x;
bed_dy = params.d_y;
mu_lx_val = params.mu_lx;
mu_ly_val = params.mu_ly;
mu_r_val = params.mu_r;

%% 2. Numerical State-Space Models

% Substitute numerical values into the symbolic matrices derived in Q1.3.

parameters_sym = ...
    [m, r_m, J_m, K_m, R_m, L_m, mu_lx, mu_ly, mu_r];

parameters_num = ...
    [m_val, r_m_val, J_m_val, K_m_val, R_m_val, ...
     L_m_val, mu_lx_val, mu_ly_val, mu_r_val];

Ax_num = double(subs(A_x, parameters_sym, parameters_num));
Bx_num = double(subs(B_x, parameters_sym, parameters_num));

Ay_num = double(subs(A_y, parameters_sym, parameters_num));
By_num = double(subs(B_y, parameters_sym, parameters_num));

% Outputs: position, velocity, transformed current.

sys_x = ss(Ax_num, Bx_num, eye(3), zeros(3,1));
sys_y = ss(Ay_num, By_num, eye(3), zeros(3,1));

fprintf('Numerical state-space models initialized.\n');

%% 3. Reference Trajectory Design

shape_names = {'Ellipse', 'Diamond'};
center = [params.d_x/2, params.d_y/2]; % [TRAJECTORY DESIGN CHOICE] Bed center [m]
a = 0.06;              % [TRAJECTORY DESIGN CHOICE] Ellipse/diamond horizontal semi-axis [m]
b = 0.04;              % [TRAJECTORY DESIGN CHOICE] Ellipse/diamond vertical semi-axis [m]
T_ellipse = 8;         % [TRAJECTORY DESIGN CHOICE] Ellipse traversal time [s]
dt = 0.005;            % [SIMULATION DESIGN CHOICE] Sampling interval [s]

% Match mean path speed to the original ellipse, allowing different profiles.
ellipse_length = integral(@(s) hypot(a*sin(s), b*cos(s)), 0, 2*pi);
diamond_length = 4*hypot(a,b);
path_lengths = [ellipse_length, diamond_length];
average_speed = ellipse_length/T_ellipse;
% Round upward so all diamond vertices fall exactly on the uniform time grid.
traversal_times = 4*dt*ceil((path_lengths/average_speed)/(4*dt));
traversal_times(1) = T_ellipse;
results = struct([]);

%% 4. Input Voltage Design and 5. State-Space Simulation

for shape_index = 1:numel(shape_names)
    shape_name = shape_names{shape_index};
    T = traversal_times(shape_index);
    t = (0:round(T/dt))'*dt;
    [position_ref, velocity_ref, acceleration_ref, jerk_ref] = ...
        trajectoryReference(shape_name, t, T, center, a, b);

    % Mechanical inverse model: transformed reference currents and derivatives.
    ix_ref = (acceleration_ref(:,1)-Ax_num(2,2)*velocity_ref(:,1))/Ax_num(2,3);
    iy_ref = (acceleration_ref(:,2)-Ay_num(2,2)*velocity_ref(:,2))/Ay_num(2,3);
    ix_dot_ref = (jerk_ref(:,1)-Ax_num(2,2)*acceleration_ref(:,1))/Ax_num(2,3);
    iy_dot_ref = (jerk_ref(:,2)-Ay_num(2,2)*acceleration_ref(:,2))/Ay_num(2,3);

    % Electrical inverse model: applied voltages, without saturation.
    ux = (ix_dot_ref-Ax_num(3,2)*velocity_ref(:,1)-Ax_num(3,3)*ix_ref)/Bx_num(3);
    uy = (iy_dot_ref-Ay_num(3,2)*velocity_ref(:,2)-Ay_num(3,3)*iy_ref)/By_num(3);
    motor_voltage = [ux+uy, ux-uy];
    motor_current_ref = [ix_ref+iy_ref, ix_ref-iy_ref];

    initial_x = [position_ref(1,1); velocity_ref(1,1); ix_ref(1)];
    initial_y = [position_ref(1,2); velocity_ref(1,2); iy_ref(1)];
    response_x = lsim(sys_x, ux, t, initial_x);
    response_y = lsim(sys_y, uy, t, initial_y);
    position_actual = [response_x(:,1), response_y(:,1)];
    % Recover physical motor currents from simulated states.
    motor_current = [response_x(:,3)+response_y(:,3), ...
                     response_x(:,3)-response_y(:,3)];

    results(shape_index).name = shape_name;
    results(shape_index).t = t;
    results(shape_index).position_ref = position_ref;
    results(shape_index).velocity_ref = velocity_ref;
    results(shape_index).acceleration_ref = acceleration_ref;
    results(shape_index).jerk_ref = jerk_ref;
    results(shape_index).position_actual = position_actual;
    results(shape_index).motor_voltage = motor_voltage;
    results(shape_index).motor_current_ref = motor_current_ref;
    results(shape_index).motor_current = motor_current;
    results(shape_index).rmse_mm = 1000*sqrt(mean(sum((position_actual-position_ref).^2,2)));
    results(shape_index).peak_voltage = max(abs(motor_voltage(:)));
    results(shape_index).peak_current = max(abs(motor_current(:)));
    results(shape_index).traversal_time = t(end);
    results(shape_index).voltage_violation = results(shape_index).peak_voltage > params.U_limit;
    % Check both the designed and simulated currents against the rating.
    results(shape_index).current_violation = ...
        max([abs(motor_current(:)); abs(motor_current_ref(:))]) > params.I_cont_limit;
    results(shape_index).area_violation = any( ...
        position_ref(:,1)<0 | position_ref(:,1)>params.d_x | ...
        position_ref(:,2)<0 | position_ref(:,2)>params.d_y);
end

%% 6. Physical Feasibility Checks and Comparison

comparison = table(string({results.name})', [results.rmse_mm]', ...
    [results.peak_voltage]', [results.peak_current]', [results.traversal_time]', ...
    [results.voltage_violation]', [results.current_violation]', [results.area_violation]', ...
    'VariableNames', {'Shape','Position_RMSE_mm','Peak_Motor_Voltage_V', ...
    'Peak_Motor_Current_A','Traversal_Time_s','Voltage_Violation', ...
    'Current_Violation','Print_Area_Violation'});
disp(comparison)
fprintf('Nominal feedforward with matched initial states; no feedback or robustness test.\n');
fprintf('Violation flags: 1 = exceeded, 0 = within limit. Inputs are not saturated.\n');

%% 7. Report Plots and PNG Export

trajectory_figure = figure('Name','Q1.4 - Trajectory Comparison', ...
    'Color','w','Units','centimeters','Position',[2 2 18 10]);
voltage_figure = figure('Name','Q1.4 - Motor Voltages', ...
    'Color','w','Units','centimeters','Position',[3 3 18 14]);
for shape_index = 1:numel(results)
    result = results(shape_index);
    ax = subplot(1,2,shape_index,'Parent',trajectory_figure);
    plot(ax,result.position_actual(:,1),result.position_actual(:,2),'b-','LineWidth',1.4);
    hold(ax,'on');
    plot(ax,result.position_ref(:,1),result.position_ref(:,2),'r--','LineWidth',1.4);
    axis(ax,'equal');
    xlim(ax,[0 params.d_x]); ylim(ax,[0 params.d_y]);
    xlabel(ax,'x [m]'); ylabel(ax,'y [m]');
    title(ax,[result.name ' trajectory']);
    legend(ax,'Simulated','Reference','Location','southoutside', ...
        'Orientation','horizontal');

    ax = subplot(2,1,shape_index,'Parent',voltage_figure);
    plot(ax,result.t,result.motor_voltage(:,1),'b-','LineWidth',1.4);
    hold(ax,'on');
    plot(ax,result.t,result.motor_voltage(:,2),'r--','LineWidth',1.4);
    xlabel(ax,'Time [s]'); ylabel(ax,'Voltage [V]');
    title(ax,[result.name ' - required motor voltages']);
    ylim(ax,1.1*[-result.peak_voltage result.peak_voltage]);
    legend(ax,'Left motor','Right motor','Location','southoutside', ...
        'Orientation','horizontal');
end


for report_figure = [trajectory_figure, voltage_figure]
    report_axes = findall(report_figure,'Type','axes');
    set(report_axes,'Color','w','XColor','k','YColor','k', ...
        'FontName','Arial','FontSize',11,'LineWidth',0.8,'Box','on', ...
        'XGrid','off','YGrid','off','XMinorGrid','off','YMinorGrid','off');
    set(findall(report_figure,'Type','text'),'Color','k', ...
        'FontName','Arial','FontSize',11,'FontWeight','normal');
    set(findall(report_figure,'Type','legend'),'Color','w','TextColor','k', ...
        'FontName','Arial','FontSize',10,'Box','off');
end

results_folder = fullfile(fileparts(mfilename('fullpath')),'results');
if ~exist(results_folder,'dir')
    mkdir(results_folder);
end
drawnow;
exportgraphics(trajectory_figure,fullfile(results_folder,'q14_trajectories.png'), ...
    'Resolution',300,'BackgroundColor','white');
exportgraphics(voltage_figure,fullfile(results_folder,'q14_voltages.png'), ...
    'Resolution',300,'BackgroundColor','white');

%% Q1.5 - Nozzle Modelling %%

fprintf('\n==================================================\n');
fprintf('                Q1.5 - NOZZLE MODELLING\n');
fprintf('==================================================\n\n');

syms T_n i_L v_C u_n R_n L_n C_n C_tn R_tn T_e real

% State order: nozzle temperature [K], inductor current [A], capacitor voltage [V].
x_n = [T_n; i_L; v_C];


f_n = [
    v_C^2/(R_n*C_tn) - (T_n - T_e)/(R_tn*C_tn);
    (u_n - v_C)/L_n;
    i_L/C_n - v_C/(R_n*C_n)
];

% Displays state vector and final nonlinear dynamics.
disp('Nozzle state vector x_n = [T_n; i_L; v_C]:')
pretty(x_n)

disp('Nonlinear state-space equations: dx_n/dt = f_n(x_n, u_n) =')
pretty(f_n)

fprintf('\n==================================================\n');
fprintf('         Q1.6 - PRINTING A CIRCLE OF FILAMENT\n');
fprintf('==================================================\n\n')

%% 1.Defining the circle 

v_0 = 0.40;                     % Q1.4 print speed
R = 0.1;                       % Circle radius [m] (D = 0.20 m fits inside 0.25 m bed)

loop_length = 2 * pi * R;       % Total circular perimeter [m]
t_print = loop_length / v_0;    % Total print time [s]

% Split the deposited filament into N pieces.
N = 120;
ds = loop_length / N;
s = ((1:N)' - 0.5) * ds;

% Find when the print head reaches each piece at constant speed v_0.
deposition_time = s / v_0;
deposition_time(1) = 0;


%% 2. Thermal model coefficients

rho = params.rho;               % Density [kg/m^3]
cp = params.c_p;                % Specific heat capacity [J/(kg K)]
k = params.k;                   % Thermal conductivity [W/(m K)]
w = params.filament_side;       % Square filament side [m]

T_air = params.T_e;             % Air temperature [K]
T_bed = params.T_b;             % Bed temperature [K]
T_deposit = params.T_filament_initial; % Deposited filament temperature [K]

%% 3. Time grid and temperature storage

tolerance = 1.0;                % "Nearly uniform": max-min <= 1 K
dt = min(0.01, ...
    0.4 / (2*params.k/(params.rho*params.c_p*ds^2) + ...
        (3*params.h_air + params.h_bed) /(params.rho*params.c_p*params.filament_side)));


time = (0:dt:60)';              % Simulate for at most 60 s

T = NaN(N,1);                   % NaN means "not printed yet"
T_history = NaN(N,numel(time));
T_min = NaN(numel(time),1);
T_max = NaN(numel(time),1);

previous_count = 0;
uniform_time = NaN;

%% 4. Deposit new pieces and update their temperatures

for step = 1:numel(time)

    current_time = time(step);

    % Pieces whose deposition time has arrived now exist.
    active_count = sum(deposition_time <= current_time);
    T(previous_count+1:active_count) = T_deposit;
    previous_count = active_count;

    % Record temperatures before the next time step.
    T_history(:,step) = T;
    T_active = T(1:active_count);

    T_min(step) = min(T_active);
    T_max(step) = max(T_active);

    % Stop once the completed loop is nearly uniform.
    if current_time >= t_print && active_count == N && ...
            T_max(step)-T_min(step) <= tolerance
        uniform_time = current_time;
        break
    end

    % Heat conduction between neighboring filament pieces.
    conduction = zeros(active_count,1);

    if active_count > 1
        if current_time < t_print
            % Before printing ends: an open strand.
            conduction(1) = params.k/(params.rho*params.c_p)*(T_active(2)-T_active(1))/ds^2;
            conduction(end) = params.k/(params.rho*params.c_p)*(T_active(end-1)-T_active(end))/ds^2;

            if active_count > 2
                conduction(2:end-1) = params.k/(params.rho*params.c_p) * (T_active(3:end) - 2*T_active(2:end-1) + T_active(1:end-2))/ds^2;
            end
        else
            % After printing ends: first and last pieces are neighbors.
            T_next = T_active([2:end,1]);
            T_previous = T_active([end,1:end-1]);

            conduction = params.k/(params.rho*params.c_p) * (T_next - 2*T_active + T_previous)/ds^2;
        end
    end

    air_exchange = -3*params.h_air / (params.rho*params.c_p*params.filament_side) * (T_active-params.T_e);

    bed_exchange = -params.h_bed / (params.rho*params.c_p*params.filament_side) * (T_active-params.T_b);

    % Rate of temperature change from all three heat-transfer terms.
    dT_dt = conduction + air_exchange + bed_exchange;

    % Advance the deposited pieces by one time step.
    T(1:active_count) = T_active + dt*dT_dt;
end

%5.results

time = time(1:step);
T_history = T_history(:,1:step);
T_min = T_min(1:step);
T_max = T_max(1:step);

if isnan(uniform_time)
    fprintf('The 1 K criterion was not reached within 60 s.\n');
else
    fprintf('Loop length: %.4f m\n',loop_length);
    fprintf('Nearly uniform at %.2f s from start.\n',uniform_time);
    fprintf('That is %.2f s after printing ends.\n', ...
        uniform_time-t_print);
end

%Plot: Temperature range changes

cooling_figure = figure('Color','w');
hold on

p_max = plot(time,T_max-273.15,'r','LineWidth',1.5);
p_min = plot(time,T_min-273.15,'b','LineWidth',1.5);
xline(t_print,'k:','Printing complete');

grid on
xlabel('Time since printing began [s]')
ylabel('Filament temperature [degC]')
title('Temperature range during and after printing')
legend([p_max,p_min],{'Maximum','Minimum'},'Location','best')


snapshot_times = [0.5 * t_print, t_print, t_print + 1.0, t_print + 3.0, uniform_time];
snapshot_labels = { ...
    sprintf('t = %.2f s (50%% printed)', 0.5 * t_print), ...
    sprintf('t = %.2f s (100%% printed / loop closes)', t_print), ...
    sprintf('t = %.2f s (1 s after print)', t_print + 1.0), ...
    sprintf('t = %.2f s (3 s after print)', t_print + 3.0), ...
    sprintf('t = %.2f s (Nearly uniform)', uniform_time)};

arc_figure = figure('Color', 'w');
hold on
colors = lines(numel(snapshot_times));

for k_snap = 1:numel(snapshot_times)
    % Find the closest time index in the simulation
    [~, idx] = min(abs(time - snapshot_times(k_snap)));

    % Plot temperature in degC against arc length in mm (or m)
    plot(s * 1000, T_history(:, idx) - 273.15, ...
        'LineWidth', 1.8, 'Color', colors(k_snap, :), ...
        'DisplayName', snapshot_labels{k_snap});
end

xlim([0, loop_length * 1000])
grid on
xlabel('Arc length s [mm]')
ylabel('Filament temperature [degC]')
title('Filament temperature profile along arc length s')
legend('Location', 'best')


%% Local Trajectory Function
function [p,v,acc,j] = trajectoryReference(name,t,T,center,a,b)
% Analytical time derivatives for all reference paths.
omega = 2*pi/T;
phase = omega*t;
if strcmp(name,'Diamond')
    vertices = [a 0; 0 b; -a 0; 0 -b; a 0] + center;
    segment_time = T/4;
    segment = min(floor(t/segment_time),3);
    s = max(0,min(1,(t-segment*segment_time)/segment_time));
    delta = vertices(segment+2,:)-vertices(segment+1,:);
    q = 10*s.^3-15*s.^4+6*s.^5;
    q_dot = (30*s.^2-60*s.^3+30*s.^4)/segment_time;
    q_ddot = (60*s-180*s.^2+120*s.^3)/segment_time^2;
    q_dddot = (60-360*s+360*s.^2)/segment_time^3;
    p = vertices(segment+1,:)+delta.*q;
    v = delta.*q_dot;
    acc = delta.*q_ddot;
    j = delta.*q_dddot;
    % Velocity and acceleration vanish at vertices. Jerk has finite jumps;
    % use the outgoing segment at internal vertices and incoming at t=T.
else
    sin_coeff = [0 b];
    cos_coeff = [a 0];
    p = repmat(center,numel(t),1);
    v = zeros(numel(t),2); acc = v; j = v;
    for harmonic = 1:size(sin_coeff,1)
        w = harmonic*omega;
        sn = sin(harmonic*phase); cs = cos(harmonic*phase);
        p = p + sn*sin_coeff(harmonic,:) + cs*cos_coeff(harmonic,:);
        v = v + w*(cs*sin_coeff(harmonic,:) - sn*cos_coeff(harmonic,:));
        acc = acc - w^2*(sn*sin_coeff(harmonic,:) + cs*cos_coeff(harmonic,:));
        j = j - w^3*(cs*sin_coeff(harmonic,:) - sn*cos_coeff(harmonic,:));
    end
end
end