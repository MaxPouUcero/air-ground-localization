% Author: Victor Turpin Aguayo
% ASEN 5044 - 11/28/2026
% Last edited 12/02/2026

%% Part 1 and Filters

L = 0.5; % m
x0_bar = [10 0 pi/2 -60 0 -pi/2]'; % [m, m, rad , m, m, rad]
u_bar = [2 -pi/18 12 pi/25]'; % [m/s, rad , m/s, rad/s]
dx0 = [0; 1; 0; 0; 0; 0.1];

% State matrix - LTV
A_fun = @(x) [0 0 -u_bar(1)*sin(x(3)) 0 0 0
             0 0 u_bar(1)*cos(x(3)) 0 0 0
                        zeros(1,6)
             0 0 0 0 0 -u_bar(3)*sin(x(6))
             0 0 0 0 0 u_bar(3)*cos(x(6))
                        zeros(1,6)];

% Input matrix - LTV
B_fun = @(x) [ cos(x(3)) 0 0 0
                         sin(x(3)) 0 0 0
             tan(u_bar(2))/L sec(u_bar(2))^2* u_bar(1)/L 0 0
                        0 0 cos(x(6)) 0
                        0 0 sin(x(6)) 0
                            0 0 0 1];

Dt = 0.1;
t = 0:Dt :100;
nTime = length(t);

stateNames = {'$\xi_g$ (m)','$\eta_g$ (m)','$\theta_g$ (rad)', ...
              '$\xi_a$ (m)','$\eta_a$ (m)','$\theta_a$ (rad)'};
measNames = {'$\gamma_{ag}$ (rad)','$\rho_{ga}$ (m)', ...
             '$\gamma_{ga}$ (rad)','$\xi_a$ (m)','$\eta_a$ (m)'};

%% Filters

Qtrue = readmatrix('Qtrue.csv');
Rtrue = readmatrix('Rtrue.csv');
ytrue = readmatrix('ydata.csv');

nStates = 6;
nMeas = 5;
nMC = 200; % MonteCarlo iterations
alpha = 0.05;

Qscales = [0.1, 1, 10, 100, 1000];
nCases = length(Qscales);

f = @(x,w) odeFun(x,L,u_bar ,Dt ,w);
