clc; clear; close all;

% Time parameters
T = 15;        % Total simulation time
dt = 0.001;     % Time step
tspan = 0:dt:T; % Time vector

% System parameters
m = 0.1;
Mc = 1;
L = 0.5;
g = 9.81;

% Disturbance function
d = @(t) 1; % Unit step disturbance

% Define system equations with disturbance
F = 21.582;
G = -2;
pendulum_system = @(state, t) [ 
    state(2);                                 % d(theta)/dt = theta_dot
    F * state(1) + G * (153.985 * state(1) + 8.8 * state(2) + 1)  % Kp = -153.985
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

% Compute steady-state error
error = abs(theta(end));
fprintf('The steady-state error observed is: %d\n', error);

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
