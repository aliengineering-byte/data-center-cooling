%% Simulink model of the coolant temperature loop
% Builds coolant_pid.slx from the fitted process and runs it: the set point goes from 40 to 42 C at 100 s,
% and the heater power drops from 1 kW to 0.5 kW at 900 s. Run tune_pid first.
load('pid_gains.mat', 'K', 'tau', 'theta', 'Kp', 'Ti')
m = 'coolant_pid';
if bdIsLoaded(m), close_system(m, 0), end
if isfile([m '.slx']), delete([m '.slx']), end      % the file is written again below
new_system(m)
if usejava('desktop'), open_system(m), end
add = @(lib, name, pos, varargin) add_block(lib, [m '/' name], 'Position', pos, varargin{:});
add('simulink/Sources/Step', 'Set point', [30 95 60 125], 'Time', '100', 'Before', '40', 'After', '42');
add('simulink/Math Operations/Sum', 'Error', [105 100 125 120], 'Inputs', '-+', 'IconShape', 'round');
add('simulink/Continuous/PID Controller', 'PI controller', [160 90 230 130], 'Controller', 'PI', ...
    'P', 'Kp', 'I', 'Kp/Ti', 'InitialConditionForIntegrator', 'u0', 'LimitOutput', 'on', ...
    'UpperSaturationLimit', '1', 'LowerSaturationLimit', '0', 'AntiWindupMode', 'clamping');
add('simulink/Math Operations/Sum', 'Change of valve', [270 100 290 120], 'Inputs', '+-', 'IconShape', 'round');
add('simulink/Sources/Constant', 'Valve at start', [255 170 305 190], 'Value', 'u0');
add('simulink/Continuous/Transport Delay', 'Dead time', [330 92 375 128], 'DelayTime', 'theta');
add('simulink/Math Operations/Sum', 'Heat', [410 100 430 120], 'Inputs', '++', 'IconShape', 'round');
add('simulink/Sources/Step', 'Heater to half', [405 30 435 60], 'Time', '900', 'Before', '0', 'After', 'dq');
add('simulink/Continuous/Transfer Fcn', 'Coolant tank', [470 90 545 130], 'Numerator', 'K', 'Denominator', '[tau 1]');
add('simulink/Math Operations/Sum', 'Temperature', [580 100 600 120], 'Inputs', '++', 'IconShape', 'round');
add('simulink/Sources/Constant', 'Start temperature', [565 170 615 190], 'Value', '40');
add('simulink/Sinks/Scope', 'Scope', [680 95 710 125]);
add('simulink/Sinks/To Workspace', 'T_in', [680 40 740 65], 'VariableName', 'T_in', 'SaveFormat', 'Timeseries');
add('simulink/Sinks/To Workspace', 'valve', [270 40 330 65], 'VariableName', 'valve', 'SaveFormat', 'Timeseries');
c = @(a, b) add_line(m, a, b, 'autorouting', 'smart');
c('Set point/1', 'Error/1');          c('Error/1', 'PI controller/1');     c('PI controller/1', 'Change of valve/1');
c('Valve at start/1', 'Change of valve/2');  c('Change of valve/1', 'Dead time/1');  c('Dead time/1', 'Heat/1');
c('Heater to half/1', 'Heat/2');      c('Heat/1', 'Coolant tank/1');       c('Coolant tank/1', 'Temperature/1');
c('Start temperature/1', 'Temperature/2');  c('Temperature/1', 'Scope/1'); c('Temperature/1', 'T_in/1');
c('PI controller/1', 'valve/1');      c('Temperature/1', 'Error/2');
u0 = 0.42;                                        % valve opening at 40 C and 1 kW
dq = u0/2;                                        % half the heat acts like a valve opened further by u0/2
w = get_param(m, 'ModelWorkspace');
for v = {'K', 'tau', 'theta', 'Kp', 'Ti', 'u0', 'dq'}, assignin(w, v{1}, eval(v{1})), end
set_param(m, 'StopTime', '1800', 'Solver', 'ode45', 'MaxStep', '1')
save_system(m)
out = sim(m);
T = out.T_in;  a = T.Time >= 100 & T.Time < 900;  b = T.Time >= 900;
fprintf('Set point step: overshoot %.2f K, within 0.1 K after %.0f s\n', max(T.Data(a)) - 42, ...
    max([0; T.Time(a & abs(T.Data - 42) > 0.1)]) - 100)
fprintf('Heater to half: largest deviation %.2f K, within 0.1 K after %.0f s\n', max(abs(T.Data(b) - 42)), ...
    max(T.Time(b & abs(T.Data - 42) > 0.1)) - 900)
valve = out.valve;  save('simulink_run.mat', 'T', 'valve')
try
    print(['-s' m], '-dpng', '-r200', 'coolant_pid_diagram.png')
catch e
    disp(e.message)
end
