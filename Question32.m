%% Q3.2 - Printing of square
% Run ModellingQ1.m first

fprintf('\n==================================================\n');
fprintf('                 Q3.2 - Square printing\n');
fprintf('==================================================\n\n');

% 1. Square reference

squareSide = 0.080;                         % Square side length [m]
squareCentre = [params.d_x/2, params.d_y/2];
halfSide = squareSide/2;

% Square: bottom-left, bottom-right, top-right,top-left and back to bottom-left.
squareVertices = [
    squareCentre(1)-halfSide, squareCentre(2)-halfSide;
    squareCentre(1)+halfSide, squareCentre(2)-halfSide;
    squareCentre(1)+halfSide, squareCentre(2)+halfSide;
    squareCentre(1)-halfSide, squareCentre(2)+halfSide;
    squareCentre(1)-halfSide, squareCentre(2)-halfSide
];
% 2. Model data

model = struct;
model.p  = params;
model.Ax = Ax_num;
model.Bx = Bx_num;
model.Ay = Ay_num;
model.By = By_num;

model.vertices  = squareVertices;
model.sideLength = squareSide;
model.edgeTime   = 2.0;      % Time assigned to each square edge [s].
model.Kp = 20;               % Position feedback gain [V/m]
model.Kd = 2;                % Velocity feedback gain [V s/m]

% Edge-completion tolerances using the angular sensors.
model.angleTolerance        = 1e-2; % [rad]
model.angularSpeedTolerance = 1e-2; % [rad/s]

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

% Filament required for the complete square.
feedDiameter = 1.75e-3;                         % Incoming filament diameter [m]
feedArea = pi*(feedDiameter/2)^2;               % Incoming filament area [m^2]
beadArea = params.filament_side^2;              % Deposited bead area [m^2]
model.edgeLength = squareSide;
model.feedPerMeter = beadArea/feedArea;
model.feedPerEdge = model.feedPerMeter*model.edgeLength;

model.totalFeedRequired = 4*model.feedPerEdge;

% The spool contains 2x more filament than the square requires
model.initialBlue = 2*model.totalFeedRequired;
model.blueRefill   = 2*model.totalFeedRequired;
model.orangeRefill = 2*model.totalFeedRequired;




% 2. Initial Continuous State z (12x1) & Discrete Context ctx
% State order:
% 1:x, 2:vx, 3:ix, 4:y, 5:vy, 6:iy, 7:T_n, 8:i_L, 9:v_C, 10:filament, 11:pathTime, 12:wipeDist

startPoint = model.vertices(1,:);

z = [
    startPoint(1);                         
    0;                                     % x velocity
    0;                                     % transformed x current
    startPoint(2);                         % y
    0;                                     % y velocity
    0;                                     % transformed y current
    params.T_n_ref;                        % nozzle temperature
    model.holdVoltage/params.R_n;          % heater current
    model.holdVoltage;                     % heater voltage
    model.initialBlue;                     % remaining filament
    0;                                     % square path timer
    0                                      % wiping distance
    ];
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
eventName     = {'Start square'};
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

% Plot square reconstructed from the motor-angle sensors

r_m = model.p.r_m;

% Simulated left and right encoder measurements.
thetaLHistory = (stateHistory(:,1)+stateHistory(:,4))/r_m;

thetaRHistory = (stateHistory(:,1)-stateHistory(:,4))/r_m;

% Reconstruct the Cartesian path using only the encoder measurements.
xEncoder = r_m/2*(thetaLHistory+thetaRHistory);
yEncoder = r_m/2*(thetaLHistory-thetaRHistory);

squareFigure = figure('Color','w','Name','Printed Square');

% Required perfect square.
plot(model.vertices(:,1),model.vertices(:,2),'k--','LineWidth',1.5, ...
    'DisplayName','Required square');

hold on;

% Path reconstructed from the two motor encoders.
plot(xEncoder,yEncoder,'b-','LineWidth',2,'DisplayName','Encoder-reconstructed path');

% Required corner positions.
plot(model.vertices(1:4,1),model.vertices(1:4,2),'ro','MarkerFaceColor','r','MarkerSize',5, ...
    'DisplayName','Square vertices');

axis equal;
grid on;

xlim([0,params.d_x]);
ylim([0,params.d_y]);

xlabel('Encoder-reconstructed x position [m]');
ylabel('Encoder-reconstructed y position [m]');
title('Perfect square using the two motor-angle sensors');
legend('Location','best');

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
            % Time measured from the start of the current edge.
            edgeStartTime = (ctx.edge-1)*model.edgeTime;
            localTime = max(0, z(11)-edgeStartTime);
            startVertex = model.vertices(ctx.edge,:);
            targetVertex = model.vertices(ctx.edge+1,:);
            % Desired position and velocity along the current square edge.
            [positionRef, velocityRef] = squareEdgeReference(localTime, model.edgeTime, startVertex, targetVertex);
            % Feedforward voltage calculated using the Q1.3 model.
            [uxFF, uyFF] = q1InverseVoltage(localTime, model.edgeTime, startVertex, targetVertex, model);

            % Motor-angle sensor measurements
            r_m = model.p.r_m;
            % Left and right motor angles obtained
            thetaL = (z(1) + z(4))/r_m;
            thetaR = (z(1) - z(4))/r_m;
            % Angular velocities obtained 
            omegaL = (z(2) + z(5))/r_m;
            omegaR = (z(2) - z(5))/r_m;
            % Desired motor angles corresponding to the square reference
            thetaLRef = (positionRef(1) + positionRef(2))/r_m;
            thetaRRef = (positionRef(1) - positionRef(2))/r_m;
            omegaLRef = (velocityRef(1) + velocityRef(2))/r_m;
            omegaRRef = (velocityRef(1) - velocityRef(2))/r_m;
            % Motor-angle and angular-velocity errors
            thetaLError = thetaLRef-thetaL;
            thetaRError = thetaRRef-thetaR;
            omegaLError = omegaLRef-omegaL;
            omegaRError = omegaRRef-omegaR;
            % Convert the encoder errors into the decoupled x and y channels
            xError = r_m/2*(thetaLError+thetaRError);
            yError = r_m/2*(thetaLError-thetaRError);
            vxError = r_m/2*(omegaLError+omegaRError);
            vyError = r_m/2*(omegaLError-omegaRError);
            % Feedforward plus encoder-based feedback.
            ux = uxFF + model.Kp*xError + model.Kd*vxError;
            uy = uyFF + model.Kp*yError + model.Kd*vyError;
            printSpeed = hypot(velocityRef(1),velocityRef(2));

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

function [position, velocity] = squareEdgeReference(t, T, pStart, pGoal)
s = max(0,min(1,t/T));
% Quintic interpolation and its time derivative.
positionScale = 10*s^3-15*s^4+6*s^5;
velocityScale = (30*s^2-60*s^3+30*s^4)/T;
displacement = pGoal-pStart;
position = pStart+displacement*positionScale;
velocity = displacement*velocityScale;

if t >= T
    position = pGoal;
    velocity = [0,0];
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
            r_m = model.p.r_m;
            thetaL = (z(1)+z(4))/r_m;
            thetaR = (z(1)-z(4))/r_m;
            omegaL = (z(2)+z(5))/r_m;
            omegaR = (z(2)-z(5))/r_m;
            targetVertex = model.vertices(ctx.edge+1,:);
            thetaLTarget = (targetVertex(1)+targetVertex(2))/r_m;
            thetaRTarget = (targetVertex(1)-targetVertex(2))/r_m;
            angleError = max(abs([thetaLTarget-thetaL;thetaRTarget-thetaR]));

            angularSpeed = max(abs([omegaL;omegaR]));
            value = max( angleError/model.angleTolerance, angularSpeed/model.angularSpeedTolerance) - 1;

            direction = -1;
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
            z(11) = ctx.edge*model.edgeTime;

            if ctx.edge == 4
                finished = true;
                eventText = 'Fourth edge complete; square complete';

            else
                if z(10) < model.feedPerEdge
                    ctx.request = 'F';
                else
                    ctx.request = 'none';
                end

                if strcmp(ctx.request,'none')
                    eventText = sprintf( ...
                        'Edge %d complete from encoder measurements',ctx.edge);

                    ctx.edge = ctx.edge+1;

                else
                    eventText = sprintf('Edge %d: insufficient filament; stop printing',ctx.edge);

                    ctx.mode = 'qS';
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