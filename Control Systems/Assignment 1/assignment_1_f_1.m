clc; clear; close all;

% Time parameters
T = 20;       % Total simulation time
dt = 0.001;   % Time step
tspan = 0:dt:T;  % Time vector

% System parameters
m = 0.1;   % Mass of pendulum
Mc = 1;    % Mass of cart
L = 0.5;   % Length of pendulum
g = 9.81;  % Gravity

% Define the system of ODEs
pendulum_system = @(state) [
    state(2); % dx/dt = y (theta_dot)
    ((sin(state(1)) * (-(m*L*(state(2)^2)*cos(state(1))) + (Mc+m)*g)) - cos(state(1))) / (L * (Mc + m*(sin(state(1))^2)))
];

% Runge-Kutta 4 function
rk4 = @(f, y, dt) (y + (dt/6) * (f(y) + 2*f(y + (dt/2) * f(y)) ...
    + 2*f(y + (dt/2) * f(y + (dt/2) * f(y))) + f(y + dt * f(y + (dt/2) * f(y + (dt/2) * f(y))))));

% Initial condition (theta = 10 degrees, theta_dot = 0)
state = [10 * pi / 180; 0];
states = zeros(length(tspan), 2);
states(1, :) = state';

% Solve using RK4
for i = 2:length(tspan)
    state = rk4(pendulum_system, state, dt);
    states(i, :) = state';
end

% Plot theta vs. time
figure;
plot(tspan, states(:,1), 'b-', 'LineWidth', 2);
xlabel('Time (s)');
ylabel('\theta (rad)');
title('Theta vs. Time for Initial Condition (\theta = 10°)');
grid on;

% Plot theta_dot vs. time
figure;
plot(tspan, states(:,2), 'r-', 'LineWidth', 2);
xlabel('Time (s)');
ylabel('\theta dot (rad/s)');
title('Theta Dot vs. Time for Initial Condition (\theta = 10°)');
grid on;
