%% PI controller of the coolant temperature
% Reads the open-loop valve step of the bench (valve 40 -> 50 %, 3 L/min, 1 kW), fits a first-order
% model with dead time and sets the gains with the SIMC rule. Base MATLAB only.
T  = readtable('valve_step.csv');
t  = T.time_s;  y = T.T_in_C;  du = 0.10;
y0 = mean(y(t < 0));
model = @(p) y0 + p(1)*du*(1 - exp(-max(t - p(3), 0)/p(2)));      % p = [gain, time constant, dead time]
p  = fminsearch(@(p) sum((model(p) - y).^2), [-40 250 5], optimset('MaxFunEvals', 5000, 'MaxIter', 5000));
K = p(1);  tau = p(2);  theta = p(3);
tc = 2*theta;                                     % closed-loop time constant, two dead times
Kp = tau/(-K*(tc + theta));                       % 1/K, a warmer coolant opens the valve
Ti = min(tau, 4*(tc + theta));                    % s
fprintf('Process: %.1f K per unit valve, time constant %.0f s, dead time %.1f s\n', K, tau, theta)
fprintf('Controller: Kp = %.2f 1/K, Ti = %.0f s\n', Kp, Ti)
save('pid_gains.mat', 'K', 'tau', 'theta', 'Kp', 'Ti')
