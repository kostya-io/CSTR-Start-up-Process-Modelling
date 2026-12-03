%% Task 2 – Dynamic simulation of CSTR (URN7 = 5, uses k4 reaction)
clear; clc; close all;

%% Parameters
k1  = 0.003;           % M^-1 s^-1  (A+B -> C+D)
k2  = 0.002;           % M^-1 s^-1  (C+B -> S1+D)
k4  = 0.002;           % M^-1 s^-1  (A+B -> S3)  URN digit 5

CA0 = 1.0;             % M, feed concentration of A
CB0 = 1.0;             % M, feed concentration of B
CC0_feed = 0.0;        % M, feed concentration of C

Qin  = 5.0;            % L/s, inlet flowrate
Qout_design = 5.0;     % L/s, outlet flowrate when level reached
V_design = 5000.0;     % L, design volume (5 m^3 with a = 1 m^2)

a = 1.0;               % m^2, cross-sectional area of reactor

%% Initial conditions
% Reactor is nominally empty. Numerically we cannot start at V=0 because the
% model has terms Qin/V, so we assume a very small initial holdup with feed
% composition (physically: a fraction of a second after start-up).
V0  = 1.0;             % L, small non-zero initial volume

CA_init = CA0;         % M
CB_init = CB0;         % M
CC_init = 0.0;         % M

y0 = [CA_init; CB_init; CC_init; V0];   % state vector [CA, CB, CC, V]

%% Time span for simulation
t_final = 4000;        % s, long enough to see steady behaviour
tspan   = [0 t_final];

%% Solve ODE system
odefun = @(t,y) cstr_odes(t,y,Qin,Qout_design,V_design, ...
                          CA0,CB0,CC0_feed,k1,k2,k4);

opts = odeset('RelTol',1e-6,'AbsTol',1e-9);
[t, y] = ode45(odefun, tspan, y0, opts);

% Extract results
CA = y(:,1);
CB = y(:,2);
CC = y(:,3);
V  = y(:,4);                  % L
h  = V/1000 / a;              % m (V[L] -> m^3 by /1000, then /a)

%% Plots
figure;

subplot(2,1,1);
plot(t, CA, t, CB, t, CC, 'LineWidth', 1.5);
xlabel('Time (s)');
ylabel('Concentration (M)');
legend('C_A','C_B','C_C','Location','best');
title('Component concentrations vs time');
grid on;

subplot(2,1,2);
plot(t, h, 'LineWidth', 1.5);
xlabel('Time (s)');
ylabel('Liquid level h (m)');
title('Reactor liquid level vs time');
yline(5,'--','Design level');
grid on;

%% ---------------- Local function: model equations ---------------- %%
function dydt = cstr_odes(~, y, Qin, Qout_design, V_design, ...
                          CA0, CB0, CC0_feed, k1, k2, k4)
    % Unpack state vector
    CA = y(1);   % M
    CB = y(2);   % M
    CC = y(3);   % M
    V  = y(4);   % L

    % ----- Volume balance -----
    if V < V_design
        Qout = 0;            % no outflow until design level reached
    else
        Qout = Qout_design;  % constant outflow after that
    end
    dVdt = Qin - Qout;       % L/s

    % ----- Reaction rates (M/s) -----
    r1 = k1 * CA * CB;       % A+B -> C+D
    r2 = k2 * CC * CB;       % C+B -> S1+D
    r3 = k4 * CA * CB;       % A+B -> S3        (URN digit 5)

    % Net production rates R_i (M/s)
    RA = -(r1 + r3);
    RB = -(r1 + r2 + r3);
    RC =  (r1 - r2);

    % ----- Component balances (variable-volume CSTR) -----
    % dCi/dt = (Qin/V)(Ci0 - Ci) + Ri
    dCAdt = Qin/V * (CA0      - CA) + RA;
    dCBdt = Qin/V * (CB0      - CB) + RB;
    dCCdt = Qin/V * (CC0_feed - CC) + RC;

    % Return derivative vector
    dydt = [dCAdt; dCBdt; dCCdt; dVdt];
end
