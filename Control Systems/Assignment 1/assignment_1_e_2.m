clc; clear; close all;

% Time parameters
T = 20;       % Total simulation time
dt = 0.001;   % Time step
tspan = 0:dt:T; % Time range

% System parameters
m = 0.1;   % Mass of pendulum
Mc = 1;    % Mass of cart
L = 0.5;   % Length of pendulum
g = 9.81;  % Gravity
u = 1;     % Control input (constant)

% Define system of equations
system1 = @(state) [
    state(2);
    21.582 * state(1) - 2 * u
];

system2 = @(state) [
    state(2);
    (-(Mc + m) * g * (state(1) - pi) + u) / (L * Mc)
];

% Runge-Kutta 4 method
rk4 = @(f, y, dt) (y + (dt/6) * (f(y) + 2*f(y + (dt/2) * f(y)) ...
    + 2*f(y + (dt/2) * f(y + (dt/2) * f(y))) + f(y + dt * f(y + (dt/2) * f(y + (dt/2) * f(y))))));

% Initial conditions
init_theta1 = [0; 0];
init_theta2 = [pi; 0];

states1 = zeros(length(tspan), 2);
states2 = zeros(length(tspan), 2);

states1(1, :) = init_theta1';
states2(1, :) = init_theta2';

for i = 2:length(tspan)
    states1(i, :) = rk4(system1, states1(i-1, :)', dt)';
    states2(i, :) = rk4(system2, states2(i-1, :)', dt)';
end

% Plot theta1 vs time
figure;
plot(tspan, states1(:,1), 'b-', 'LineWidth', 2);
xlabel('Time (s)');
ylabel('\theta_1 (rad)');
title('Theta_1 vs Time at (0,0)');
grid on;

% Plot theta1_dot vs time
figure;
plot(tspan, states1(:,2), 'r-', 'LineWidth', 2);
xlabel('Time (s)');
ylabel('\theta_1 dot (rad/s)');
title('Theta_1 Dot vs Time at (0,0)');
grid on;

% Plot theta2 vs time
figure;
plot(tspan, states2(:,1), 'b-', 'LineWidth', 2);
xlabel('Time (s)');
ylabel('\theta_2 (rad)');
title('Theta_2 vs Time at (\pi,0)');
grid on;

% Plot theta2_dot vs time
figure;
plot(tspan, states2(:,2), 'r-', 'LineWidth', 2);
xlabel('Time (s)');
ylabel('\theta_2 dot (rad/s)');
title('Theta_2 Dot vs Time at (\pi,0)');
grid on;
