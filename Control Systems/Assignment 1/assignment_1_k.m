clc; clear; close all;

% Time parameters
T = 100;        % Total simulation time
dt = 0.001;     % Time step
tspan = 0:dt:T; % Time vector

% System parameters
m = 0.1;
Mc = 1;
L = 0.5;
g = 9.81;

% Define system equations with disturbance
F = 21.582;
G = -2;
pendulum_system = @(state, t) [ 
    state(2);                                 % d(theta)/dt = theta_dot
    F * state(1) + G * (11 * state(1))  % Kp = -11
];

% Runge-Kutta 4 function
rk4 = @(f, y, dt) ( y + (dt/6) * (f(y) + 2*f(y + (dt/2) * f(y)) ...
    + 2*f(y + (dt/2) * f(y + (dt/2) * f(y))) + f(y + dt * f(y + (dt/2) * f(y + (dt/2) * f(y))))));

% Initial condition (theta = 10 degrees, theta_dot = 0)
state = [10 * pi / 180; 0];
states = zeros(length(tspan), 2);
states(1, :) = state';

% Solve using RK4
for i = 2:length(tspan)
    states(i, :) = rk4(pendulum_system, states(i-1, :)', dt)';
end

% Extract theta and theta_dot
theta = states(:,1);
theta_dot = states(:,2);

% Plot theta vs. time
figure;
plot(tspan, theta, 'b-', 'LineWidth', 2);
xlabel('Time (s)');
ylabel('\theta (rad)');
title('Theta vs. Time with Unit Step Disturbance');
grid on;

% Plot theta_dot vs. time
figure;
plot(tspan, theta_dot, 'r-', 'LineWidth', 2);
xlabel('Time (s)');
ylabel('\theta dot (rad/s)');
title('Theta Dot vs. Time with Unit Step Disturbance');
grid on;

% Define the characteristic equation: s^2 - 21.582 = 0
s = tf('s');
%Kp = -10.791;
Kp = -11;
H = -2 / (s^2 - 21.582 -2*Kp);  % Define the transfer function
% Plot pole-zero map
figure;
pzmap(H);
title('Pole-Zero Map of the System');
grid on;
 