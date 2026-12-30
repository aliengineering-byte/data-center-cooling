%% The same loop in plain MATLAB, as a check on Simulink
load('pid_gains.mat', 'K', 'tau', 'theta', 'Kp', 'Ti')
dt = 0.05;  t = (0:dt:1800)';  n = numel(t);  u0 = 0.42;  nd = round(theta/dt);
y = 40*ones(n, 1);  u = u0*ones(n, 1);  I = u0;  x = 0;
for k = 1:n-1
    sp = 40 + 2*(t(k) >= 100);  e = y(k) - sp;
    v = Kp*e + I;  u(k) = min(1, max(0, v));
    if v > 0 && v < 1, I = I + Kp/Ti*e*dt; end
    d = 0;  if k > nd, d = u(k-nd) - u0; end
    x = x + dt/tau*(K*(d + u0/2*(t(k) >= 900)) - x);
    y(k+1) = 40 + x;
end
a = t >= 100 & t < 900;  b = t >= 900;
fprintf('Plain MATLAB: overshoot %.2f K, within 0.1 K after %.0f s; heater to half: %.2f K, within 0.1 K after %.0f s\n', ...
    max(y(a)) - 42, max(t(a & abs(y - 42) > 0.1)) - 100, max(abs(y(b) - 42)), max(t(b & abs(y - 42) > 0.1)) - 900)
save('loop_check.mat', 't', 'y', 'u')
