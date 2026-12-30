%% Thermal resistance of the cold plate from the bench log
% Reads test_run.csv: steady points at five flows, a power step and a pump failure. Base MATLAB only.
T = readtable('test_run.csv', 'TextType', 'string');
rho = 1007.2;  cp = 3980;                         % 25 % propylene glycol in water

%% Steady points
r = T(T.state == "RECORD", :);
group = [1; 1 + cumsum(diff(r.time_s) > 1)];
s = @(x) splitapply(@mean, x, group);
Q = s(r.flow_Lmin);  P = s(r.power_W);  Tin = s(r.T_in_C);  Tout = s(r.T_out_C);  Tlid = s(r.T_lid_C);
Tc = s(r.T_chip_C);  dp = s(r.dp_kPa);
R = (Tc - Tin)./P;                                % K/W
u_T = 0.2;  u_P = 0.005;  u_Q = 0.01;             % sensor limits, 95 %: K, share of reading, share of reading
u_R = R.*sqrt(2*(u_T./(Tc - Tin)).^2 + u_P^2);
balance = rho*cp*Q/60000.*(Tout - Tin)./P;
u_bal = balance.*sqrt(2*(u_T./(Tout - Tin)).^2 + u_P^2 + u_Q^2);
disp(table(Q, P, Tin, Tc, R, u_R, balance, u_bal, dp))

%% Resistance against 1/flow: the intercept does not depend on the flow
c  = polyfit(1./Q, R, 1);
Rl = (Tlid - Tin)./P;  cl = polyfit(1./Q, Rl, 1);
R_film = 1/172.1;  R_cu = (1e-3 + 1.5e-3)/390/0.0025;   % fins and film (theory), copper of lid and base
A = 2500;                                         % mm2
rng(1);  N = 5000;  g = zeros(N, 1);  a = zeros(N, 1);
for k = 1:N                                       % sensor errors within their limits
    e = 0.1*randn(1, 3);  f = 1 + 0.0025*randn;   % K and share; one standard deviation is half the limit
    pk = polyfit(1./(Q*(1 + 0.005*randn)), (Tlid + e(1) - Tin - e(2))./(P*f), 1);
    g(k) = (pk(2) - R_film*(1 + 0.05*randn) - R_cu)*A;
    qk = polyfit(1./Q, (Tc + e(3) - Tin - e(2))./(P*f), 1);  a(k) = qk(2);
end
grease = (cl(2) - R_film - R_cu)*A;
fprintf('Chip to inlet: R = %.4f (+/- %.4f) + %.4f/Q K/W with Q in L/min\n', c(2), 2*std(a), c(1))
fprintf('Grease layer: %.1f +/- %.1f mm2 K/W\n', grease, 2*std(g))

%% Power step: time to 63 % of the rise
z = T(T.state == "POWER_STEP", :);  t = z.time_s - z.time_s(1);  y = z.T_chip_C;
y0 = mean(T.T_chip_C(T.state == "ZERO" & T.time_s > z.time_s(1) - 20));  y1 = mean(y(t > 200));
fprintf('Power step: %.1f K, 63 %% after %.2f s, 95 %% after %.1f s\n', y1 - y0, ...
    t(find(y > y0 + 0.632*(y1 - y0), 1)), t(find(y > y0 + 0.95*(y1 - y0), 1)))

%% Pump failure
f = T(T.state == "PUMP_LOSS" | T.state == "ALARM", :);
fprintf('Pump failure: heater off after %.1f s, chip at most %.1f C\n', ...
    f.time_s(find(f.state == "ALARM", 1)) - f.time_s(1), max(f.T_chip_C))

%% Figure
set(groot, 'defaultTextInterpreter', 'latex', 'defaultAxesTickLabelInterpreter', 'latex', 'defaultLegendInterpreter', 'latex')
fig = figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 6.5 2.3], 'Color', 'w');
tl = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile, errorbar(1./Q, R*1000, u_R*1000, 'kx', 'MarkerSize', 6), hold on
x = [0 0.75];  plot(x, polyval(c, x)*1000, 'k-'), xlim(x), ylim([25 42])
xlabel('1/flow (min/L)'), ylabel('Chip to inlet (K/kW)'), title('(a)')
nexttile, plot(t, y, 'k-'), xlim([0 12]), xlabel('Time after power on (s)'), ylabel('Chip ($^\circ$C)'), title('(b)')
nexttile, S = load('simulink_run.mat');  plot(S.T.Time/60, S.T.Data, 'k-'), xlim([0 30]), ylim([38.5 43])
xlabel('Time (min)'), ylabel('Coolant inlet ($^\circ$C)'), title('(c)')
set(findall(fig, 'Type', 'axes'), 'FontSize', 9, 'TickDir', 'in', 'Box', 'on')
exportgraphics(fig, 'matlab_results.pdf', 'ContentType', 'vector')
exportgraphics(fig, 'matlab_results.png', 'Resolution', 200)
