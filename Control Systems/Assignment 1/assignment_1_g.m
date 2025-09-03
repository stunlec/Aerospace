clc; clear; close all;

% Time parameters
T = 20;         % Total simulation time
dt = 0.001;     % Time step
tspan = 0:dt:T;  % Time vector

% System parameters
m = 0.1;
Mc = 1;
L = 0.5;
g = 9.81;
zeta = 0.6;


% Define system dynamics
F = 21.582;
G = -2;

pendulum_system = @(state) [
    state(2);
    F * state(1) + G * (37.6796 * state(1) + 4.4 * state(2))
];

% Runge-Kutta 4 method function
rk4 = @(f, y, dt) ( y + (dt/6) * (f(y) + 2*f(y + (dt/2) * f(y)) ...
    + 2*f(y + (dt/2) * f(y + (dt/2) * f(y))) + f(y + dt * f(y + (dt/2) * f(y + (dt/2) * f(y))))));

% Initial condition (theta = 10 degrees, theta_dot = 0)
state = [10 * pi / 180; 0];
states = zeros(length(tspan), 2);
states(1, :) = state';

% Compute RK4 solution
for i = 2:length(tspan)
    states(i, :) = rk4(pendulum_system, states(i-1, :)', dt)';
end

% Plot results
figure('Position', [100, 100, 1200, 600]);
plot(tspan, states(:,1), 'b-', 'LineWidth', 2);
xlabel('Time (s)', 'FontSize', 14);
ylabel('x', 'FontSize', 14);
title('Linearized System response under PD Controller with Maximum Overshoot 10% and 1s Settling Time', 'FontSize', 14);
grid on;

% Define natural system dynamics
F_natural = @(x, y) (sin(x) * (-(m * L * y^2 * cos(x)) + (Mc + m) * g)) / (L * (Mc + m * (sin(x)^2)));
G_natural = @(x) -cos(x) / (L * (Mc + m * (sin(x)^2)));

sys_natural = @(state) [
    state(2);
    F_natural(state(1), state(2)) + G_natural(state(1)) * (37.6796 * state(1) + 4.4 * state(2))  % No control input
];


% Initial condition (theta = 10 degrees, theta_dot = 0)
states_natural = zeros(length(tspan), 2);
states_natural(1, :) = state';

% Compute RK4 for natural system
for i = 2:length(tspan)
    states_natural(i, :) = rk4(sys_natural, states_natural(i-1, :)', dt)';
end

% Plot natural system behavior
figure('Position', [100, 100, 1200, 600]);
plot(tspan, states_natural(:,1), 'r-', 'LineWidth', 2);
xlabel('Time (s)', 'FontSize', 14);
ylabel('x', 'FontSize', 14);
title('Original Dynamical System Behavior with PD controller', 'FontSize', 14);
grid on;
