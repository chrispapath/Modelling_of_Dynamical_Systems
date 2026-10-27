%% Q3.1 - Diamond printing Hybrid Systems
% Run ModellingQ1.m first . Intentionally modeled the first blue spool nearly empty
%to finish at vertex 1. Vertex 3 requests orange for edge 4.

fprintf('\n==================================================\n');
fprintf('                 Q3.1 - HYBRID MODEL\n');
fprintf('==================================================\n\n');
diamond = results(2); % Q1.4 Diamond is index 2 in results

% 1. Model Setup & Hybrid Parameters
model.p        = params;
model.Ax       = Ax_num;
model.Bx       = Bx_num;
model.Ay       = Ay_num;
model.By       = By_num;
model.ref      = diamond;
model.edgeTime = diamond.traversal_time / 4;

% Steady-state heater voltage to hold 215 degC
model.holdVoltage = sqrt(params.R_n * (params.T_n_ref - params.T_e) / params.R_tn);
model.loadTemp    = 150 + 273.15; % 150 degC threshold [K]

% Durations [s] and distances [m]
model.stopTime    = 0.25;
model.saveTime    = 0.15;
model.moveTime    = 0.80;
model.contactTime = 0.20;
model.loadTime    = 1.50;
model.returnTime  = 0.90;
model.wallVoltage = -0.01;
model.wipeSpeed   = 0.04;
model.wipeTarget  = 0.02;

% Filament lengths [m] (Spool 1 finishes after Edge 1; Colour changes after Edge 3)
model.edgeLength   = hypot(0.06, 0.04);
feedRatio          = (params.filament_side^2) / (pi * (1.75e-3 / 2)^2);
model.feedPerMeter = feedRatio;
model.feedPerEdge  = model.edgeLength * feedRatio;
model.initialBlue  = 1.4 * model.feedPerEdge; % Enough for 1 edge -> triggers F after Edge 1
model.blueRefill   = 3.0 * model.feedPerEdge;
model.orangeRefill = 3.0 * model.feedPerEdge;

% 2. Initial Continuous State z (12x1) & Discrete Context ctx
% State order:
% 1:x, 2:vx, 3:ix, 4:y, 5:vy, 6:iy, 7:T_n, 8:i_L, 9:v_C, 10:filament, 11:pathTime, 12:wipeDist
z = [diamond.position_ref(1,1); 0; 0;diamond.position_ref(1,2); 0; 0; ...
     params.T_n_ref; model.holdVoltage / params.R_n; model.holdVoltage;model.initialBlue; 0; 0];

ctx.mode      = 'qP';
ctx.submode   = 'none';
ctx.edge      = 1;
ctx.entryTime = 0;
ctx.savedPos  = [0, 0];
ctx.moveStart = [0, 0];
ctx.moveGoal  = [0, 0];
ctx.moveTime  = 1;
ctx.colour    = 'blue';
ctx.request   = 'none';
ctx.spool     = 1;

% 3. Logs & Main Hybrid Simulation Loop
currentTime   = 0;
timeHistory   = 0;
stateHistory  = z.';
modeHistory   = {'qP'};
colourHistory = {'blue'};
spoolHistory  = 1;
eventTime     = 0;
eventName     = {'Start blue diamond'};
refillLog     = struct('time', [], 'before', [], 'after', [], 'type', {{}});
finished      = false;

for step = 1:80 % Adjust 80 for more complex shapes 80 assumed maximum transitions
    stepOpts = odeset('Events', @(t, z) hybridGuard(t, z, ctx, model), 'MaxStep', 0.02);

    [tSeg, zSeg, tEv, zEv] = ode15s(@(t, z) hybridDynamics(t, z, ctx, model),[currentTime, 200], z, stepOpts);

    % Log continuous segment
    nNew          = numel(tSeg) - 1;
    timeHistory   = [timeHistory;   tSeg(2:end)];
    stateHistory  = [stateHistory;  zSeg(2:end, :)];
    modeHistory   = [modeHistory;   repmat({ctx.mode}, nNew, 1)];
    colourHistory = [colourHistory; repmat({ctx.colour}, nNew, 1)];
    spoolHistory  = [spoolHistory;  repmat(ctx.spool, nNew, 1)];

    % Advance to event time and apply discrete transition
    currentTime = tEv(end);
    z           = zEv(end, :).';
    [z, ctx, eventText, refillLog, finished] = applyResetMap(currentTime, z, ctx, model, refillLog);

    % Log discrete jump
    eventTime(end+1, 1)     = currentTime;
    eventName{end+1, 1}     = eventText;
    timeHistory(end+1, 1)   = currentTime;
    stateHistory(end+1, :)  = z.';
    modeHistory{end+1, 1}   = ctx.mode;
    colourHistory{end+1, 1} = ctx.colour;
    spoolHistory(end+1, 1)  = ctx.spool;

    if finished
        break;
    end
end

% 4. Print Event Table
eventsTable = table(eventTime, eventName, 'VariableNames', {'Time_s', 'Event'});
disp(eventsTable);
fprintf('Printed edge length:          %.4f m\n', model.edgeLength);
fprintf('Incoming filament per edge:   %.4f m\n', model.feedPerEdge);
fprintf('Total hybrid simulation time: %.2f s\n', currentTime);

% 5. Generate Plots
resultsFolder = fullfile(fileparts(mfilename('fullpath')), 'results');
if ~exist(resultsFolder, 'dir')
    mkdir(resultsFolder);
end

isPrinting    = strcmp(modeHistory, 'qP');
isBluePrint   = isPrinting & strcmp(colourHistory, 'blue');
isOrangePrint = isPrinting & strcmp(colourHistory, 'orange');
isTravel      = strcmp(modeHistory, 'qM') | strcmp(modeHistory, 'qR');
blue          = [0, 0.447, 0.741];
orange        = [1, 0.450, 0.050];

% Plot 1: 2D Trajectory
figure('Color', 'w', 'Name', 'Q3.1 Printed path');
plot(stateHistory(isBluePrint, 1), stateHistory(isBluePrint, 4), '-', 'Color', blue, 'LineWidth', 2);
hold on;
plot(stateHistory(isOrangePrint, 1), stateHistory(isOrangePrint, 4), '-', 'Color', orange, 'LineWidth', 2);
plot(stateHistory(isTravel, 1), stateHistory(isTravel, 4), 'k.', 'MarkerSize', 3);
plot(0, 0, 'ks', 'MarkerFaceColor', 'k');
axis equal; grid on;
xlim([0, params.d_x]); ylim([0, params.d_y]);
xlabel('x [m]'); ylabel('y [m]');
title('Printing of Shape and Path of tool head');
legend('Blue print', 'Orange print', 'Travel', 'Wipe tower', 'Location', 'best');
exportgraphics(gcf, fullfile(resultsFolder, 'q31_path.png'), 'Resolution', 300);

% Plot 2: Nozzle Temperature Profile
figure('Color', 'w', 'Name', 'Q3.1 Nozzle temperature');
plot(timeHistory, stateHistory(:, 7) - 273.15, 'k-', 'LineWidth', 1.4);
hold on;
for k = 1:numel(refillLog.time)
    xline(refillLog.time(k), 'k:');
end
yline(model.loadTemp - 273.15, 'b--', 'Loading threshold');
yline(params.T_n_ref - 273.15, 'r--', 'Print setpoint');
grid on;
xlabel('Time [s]'); ylabel('Nozzle temperature [^\circC]');
exportgraphics(gcf, fullfile(resultsFolder, 'q31_nozzle.png'), 'Resolution', 300);

% Plot 3: Remaining Filament Length
figure('Color', 'w', 'Name', 'Q3.1 Remaining filament');
hold on;
for sIdx = 1:ctx.spool
    mask = (spoolHistory == sIdx);
    col  = blue;
    if sIdx == ctx.spool
        col = orange;
    end
    plot(timeHistory(mask), 1000 * stateHistory(mask, 10), '-', 'Color', col, 'LineWidth', 1.8);
end
for k = 1:numel(refillLog.time)
    plot([refillLog.time(k), refillLog.time(k)], ...
         1000 * [refillLog.before(k), refillLog.after(k)], 'k--', 'LineWidth', 1.5);
    text(refillLog.time(k), 1000 * refillLog.after(k), ...
         ['  ', refillLog.type{k}, ' refill'], 'VerticalAlignment', 'bottom');
end
grid on;
xlabel('Time since printing began [s]'); ylabel('Incoming filament remaining [mm]');
title('Filament consumption during printing and refill jumps');
exportgraphics(gcf, fullfile(resultsFolder, 'q31_length.png'), 'Resolution', 300);

% Plot 4: Discrete Mode Staircase
modeNames  = {'qP', 'qS', 'qSV', 'qM', 'qW', 'qO', 'qL', 'qH', 'qR'};
modeNumber = zeros(numel(modeHistory), 1);
for k = 1:numel(modeNames)
    modeNumber(strcmp(modeHistory, modeNames{k})) = k;
end
figure('Color', 'w', 'Name', 'Q3.1 Hybrid modes');
stairs(timeHistory, modeNumber, 'LineWidth', 1.3);
grid on;
yticks(1:numel(modeNames)); yticklabels(modeNames);
xlabel('Time [s]'); ylabel('Q2.1 mode');
exportgraphics(gcf, fullfile(resultsFolder, 'q31_modes.png'), 'Resolution', 300);


%  LOCAL FUNCTIONS


function dz = hybridDynamics(t, z, ctx, model)
    [ux, uy, u_n, printSpeed] = getInputs(t, z, ctx, model);

    dz = zeros(12, 1);
    % Decoupled X and Y dynamics from 1.3
    dz(1:3) = model.Ax * z(1:3) + model.Bx * ux;
    dz(4:6) = model.Ay * z(4:6) + model.By * uy;

    % Nozzle thermal & electrical dynamics
    T_n = z(7); i_L = z(8); v_C = z(9);
    dz(7) = v_C^2 / (model.p.R_n * model.p.C_tn) - (T_n - model.p.T_e) / (model.p.R_tn * model.p.C_tn);
    dz(8) = (u_n - v_C) / model.p.L_n;
    dz(9) = (i_L - v_C / model.p.R_n) / model.p.C_n;

    % Filament length, Path time & Wipe Distance
    if strcmp(ctx.mode, 'qP')
        dz(10) = -model.feedPerMeter * printSpeed;
        dz(11) = 1;
    elseif strcmp(ctx.mode, 'qW')
        dz(12) = model.wipeSpeed;
    end

    % Wall constraints (boundaries of moving)
    switch ctx.mode
        case {'qW', 'qO', 'qL', 'qH'}
            dz([1, 2, 4, 5]) = 0;
        case 'qM'
            switch ctx.submode
                case {'verticalContact', 'moveHorizontal'}
                    dz([4, 5]) = 0;
                case 'horizontalContact'
                    dz([1, 2, 4, 5]) = 0;
            end
    end
end

function [ux, uy, u_n, printSpeed] = getInputs(t, z, ctx, model)
    ux = 0; uy = 0;
    u_n = model.holdVoltage;
    printSpeed = 0;

    switch ctx.mode
        case 'qP' 
            tau = min(model.ref.t(end), max(0, z(11)));
            u_m = interp1(model.ref.t, model.ref.motor_voltage, tau, 'linear');
            v_r = interp1(model.ref.t, model.ref.velocity_ref,  tau, 'linear');
            ux  = (u_m(1) + u_m(2)) / 2;
            uy  = (u_m(1) - u_m(2)) / 2;
            printSpeed = hypot(v_r(1), v_r(2));

        case 'qM' % Move to wipe tower using exact Q1.4 inverse model
            switch ctx.submode
                case {'moveVertical', 'moveHorizontal'}
                    [ux, uy] = q1InverseVoltage(t - ctx.entryTime, ctx.moveTime, ctx.moveStart, ctx.moveGoal, model);
                case 'verticalContact'
                    uy = model.wallVoltage;
                case 'horizontalContact'
                    ux = model.wallVoltage;
            end

        case {'qO', 'qL'} % Heater OFF
            u_n = 0;

        case 'qH' % Heater full 24V power
            u_n = model.p.heater_voltage;

        case 'qR' % Return to saved vertex using exact Q1.4 inverse model
            [ux, uy] = q1InverseVoltage(t - ctx.entryTime, ctx.moveTime, ctx.moveStart, ctx.moveGoal, model);
    end
end

function [ux, uy] = q1InverseVoltage(t, T, pStart, pGoal, model) % from 1.4
    s = max(0, min(1, t / T));
    delta = pGoal - pStart;
    vel  = delta * (30*s^2 - 60*s^3 + 30*s^4) / T;
    acc  = delta * (60*s - 180*s^2 + 120*s^3) / T^2;
    jerk = delta * (60 - 360*s + 360*s^2) / T^3;
    if t >= T
        vel = [0, 0]; acc = [0, 0]; jerk = [0, 0];
    end

    ix     = (acc(1)  - model.Ax(2,2)*vel(1)) / model.Ax(2,3);
    iy     = (acc(2)  - model.Ay(2,2)*vel(2)) / model.Ay(2,3);
    ix_dot = (jerk(1) - model.Ax(2,2)*acc(1)) / model.Ax(2,3);
    iy_dot = (jerk(2) - model.Ay(2,2)*acc(2)) / model.Ay(2,3);

    ux = (ix_dot - model.Ax(3,2)*vel(1) - model.Ax(3,3)*ix) / model.Bx(3);
    uy = (iy_dot - model.Ay(3,2)*vel(2) - model.Ay(3,3)*iy) / model.By(3);
end

function [value, isTerminal, direction] = hybridGuard(t, z, ctx, model)
    isTerminal = 1;
    switch ctx.mode
        case 'qP'
            value = ctx.edge * model.edgeTime - z(11); direction = -1;
        case 'qS'
            value = t - ctx.entryTime - model.stopTime; direction = 1;
        case 'qSV'
            value = t - ctx.entryTime - model.saveTime; direction = 1;
        case 'qM'
            switch ctx.submode
                case 'moveVertical'
                    value = z(4) - 1e-4; direction = -1;
                case 'moveHorizontal'
                    value = z(1) - 1e-4; direction = -1;
                otherwise
                    value = t - ctx.entryTime - model.contactTime; direction = 1;
            end
        case 'qW'
            value = model.wipeTarget - z(12); direction = -1;
        case 'qO'
            value = z(7) - model.loadTemp; direction = -1;
        case 'qL'
            value = t - ctx.entryTime - model.loadTime; direction = 1;
        case 'qH'
            value = model.p.T_n_ref - z(7); direction = -1;
        case 'qR'
            value = t - ctx.entryTime - model.returnTime; direction = 1;
    end
end

function [z, ctx, eventText, refillLog, finished] = applyResetMap(currentTime, z, ctx, model, refillLog) % Apply the reset map and change mode after an event guard becomes true.
    finished = false;
    switch ctx.mode
        case 'qP'
            if ctx.edge == 4 %finished
                finished  = true;
                eventText = 'Orange side complete, Diamond is complete';
            else
                if ctx.edge == 3 && strcmp(ctx.colour, 'blue') %checks if its at edge 3 to call for color change
                    ctx.request = 'C';
                elseif z(10) < model.feedPerEdge % not enough filament
                    ctx.request = 'F'; 
                else
                    ctx.request = 'none'; % no replacement required
                end

                if strcmp(ctx.request, 'none')
                    eventText = sprintf('Edge %d complete; continue', ctx.edge);
                    ctx.edge  = ctx.edge + 1;
                else
                    eventText     = sprintf('Edge %d: %s; stop printing', ctx.edge, ctx.request);
                    ctx.mode      = 'qS'; %move to qS
                    ctx.entryTime = currentTime;
                end
            end

        case 'qS'
            ctx.savedPos  = [z(1), z(4)];
            ctx.mode      = 'qSV';  %switches to saving the location mode
            ctx.entryTime = currentTime;
            eventText     = 'Print-head position saved';

        case 'qSV'
            ctx.mode      = 'qM'; 
            ctx.submode   = 'moveVertical';
            ctx.entryTime = currentTime;
            ctx.moveStart = [z(1), z(4)];
            ctx.moveGoal  = [ctx.savedPos(1), 0];
            ctx.moveTime  = model.moveTime;
            eventText     = 'Move vertically toward y = 0';

        case 'qM'
            switch ctx.submode
                case 'moveVertical'
                    z([4, 5, 6])  = 0;
                    ctx.submode   = 'verticalContact';
                    ctx.entryTime = currentTime;
                    eventText     = 'Bottom wall reached';
                case 'verticalContact'
                    ctx.submode   = 'moveHorizontal';
                    ctx.entryTime = currentTime;
                    ctx.moveStart = [z(1), 0];
                    ctx.moveGoal  = [0, 0];
                    ctx.moveTime  = model.moveTime;
                    eventText     = '(V,0) detected; move horizontally';
                case 'moveHorizontal'
                    z([1, 2, 3])  = 0;
                    ctx.submode   = 'horizontalContact';
                    ctx.entryTime = currentTime;
                    eventText     = 'Left wall reached';
                case 'horizontalContact'
                    ctx.mode      = 'qW';
                    ctx.submode   = 'none';
                    ctx.entryTime = currentTime;
                    z(12)         = 0;
                    eventText     = '(H,0) detected; start wiping';
            end

        case 'qW'
            ctx.mode      = 'qO';
            ctx.entryTime = currentTime;
            eventText     = 'Wipe distance reached; heater off';

        case 'qO'
            ctx.mode      = 'qL';
            ctx.entryTime = currentTime;
            eventText     = 'Nozzle cool; load filament';

        case 'qL'
            beforeVal = z(10);
            if strcmp(ctx.request, 'F')
                z(10) = model.blueRefill;
            else
                z(10)      = model.orangeRefill;
                ctx.colour = 'orange';
            end
            ctx.spool = ctx.spool + 1;

            refillLog.time(end+1, 1)   = currentTime;
            refillLog.before(end+1, 1) = beforeVal;
            refillLog.after(end+1, 1)  = z(10);
            refillLog.type{end+1, 1}   = ctx.request;

            ctx.mode      = 'qH';
            ctx.entryTime = currentTime;
            eventText     = sprintf('%s filament loaded; heater on', ctx.colour);

        case 'qH'
            ctx.mode      = 'qR';
            ctx.entryTime = currentTime;
            ctx.moveStart = [0, 0];
            ctx.moveGoal  = ctx.savedPos;
            ctx.moveTime  = model.returnTime;
            eventText     = 'Nozzle hot; return to saved point';

        case 'qR'
            z([1, 4])       = ctx.savedPos(:);
            z([2, 3, 5, 6]) = 0;
            ctx.edge        = ctx.edge + 1;
            ctx.mode        = 'qP';
            ctx.entryTime   = currentTime;
            eventText       = 'Saved point reached; resume next edge';
    end
end