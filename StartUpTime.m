%% Task 3 – startup time to within 5% of steady-state C_C
clear; clc; close all;

%% Parameters (same as Task 2)
k1  = 0.003;     % M^-1 s^-1
k2  = 0.002;     % M^-1 s^-1
k4  = 0.002;     % M^-1 s^-1   (URN digit 5)

CA0 = 1.0;       % M
CB0 = 1.0;       % M
CC0_feed = 0.0;  % M

Qin  = 5.0;      % L/s
Qout_design = 5.0;
V_design = 5000; % L
a = 1.0;         % m^2

%% ---- 1) TRUE STEADY STATE USING fsolve ----
q_over_V = Qin / V_design;   % 1/s

ssfun = @(x) [
    q_over_V*(CA0 - x(1)) - (k1+k4)*x(1).*x(2);                 % A
    q_over_V*(CB0 - x(2)) - (k1+k4)*x(1).*x(2) - k2*x(3).*x(2); % B
    q_over_V*(0   - x(3)) + k1*x(1).*x(2) - k2*x(3).*x(2)       % C
];

x0 = [0.5; 0.5; 0.2];  % initial guess [CA, CB, CC]

opts = optimoptions('fsolve', ...
    'TolFun',1e-8, 'TolX',1e-8, 'Display','off');

[xss, fval, exitflag] = fsolve(ssfun, x0, opts);

CA_ss = xss(1);
CB_ss = xss(2);
CC_ss = xss(3);

fprintf('Steady-state: CA = %.4f M, CB = %.4f M, CC = %.4f M\n', ...
        CA_ss, CB_ss, CC_ss);

%% ---- 2) DYNAMIC SIMULATION (same ODEs as Task 2) ----
V0  = 1.0;           % small initial volume (L)
y0  = [CA0; CB0; 0; V0];

t_final = 4000;      % s (long enough to reach ss)
tspan   = [0 t_final];

odefun = @(t,y) cstr_odes(t,y,Qin,Qout_design,V_design, ...
                          CA0,CB0,CC0_feed,k1,k2,k4);

opts_ode = odeset('RelTol',1e-6,'AbsTol',1e-9);
[t, y] = ode45(odefun, tspan, y0, opts_ode);

CA = y(:,1);  CB = y(:,2);  CC = y(:,3);  V = y(:,4);

%% ---- 3) STARTUP TIME: |CC - CC_ss| <= 5% CC_ss ----
fill_time = V_design / Qin;            % time until reactor just full
band = 0.05 * CC_ss;

idx = find( abs(CC - CC_ss) <= band & t >= fill_time, 1, 'first');

t_startup = t(idx);
fprintf('Startup time ≈ %.1f s (%.2f min)\n', ...
        t_startup, t_startup/60);

%% (optional) plot C_C with 5% band
figure;
plot(t, CC, 'LineWidth',1.5); hold on;
yline(CC_ss,'--');
yline(CC_ss*(1+0.05),':');
yline(CC_ss*(1-0.05),':');
xline(t_startup,'r--');
xlabel('Time (s)'); ylabel('C_C (M)');
title('Product concentration and 5% band');
grid on;

%% -------- local ODE function (same as Task 2) --------
function dydt = cstr_odes(~, y, Qin, Qout_design, V_design, ...
                          CA0, CB0, CC0_feed, k1, k2, k4)
    CA = y(1); CB = y(2); CC = y(3); V = y(4);

    if V < V_design
        Qout = 0;
    else
        Qout = Qout_design;
    end
    dVdt = Qin - Qout;

    r1 = k1 * CA * CB;
    r2 = k2 * CC * CB;
    r3 = k4 * CA * CB;

    RA = -(r1 + r3);
    RB = -(r1 + r2 + r3);
    RC =  (r1 - r2);

    dCAdt = Qin/V * (CA0      - CA) + RA;
    dCBdt = Qin/V * (CB0      - CB) + RB;
    dCCdt = Qin/V * (CC0_feed - CC) + RC;

    dydt = [dCAdt; dCBdt; dCCdt; dVdt];
end
