clc; clear; close all;

% Time parameters
T = 20;        % Total simulation time
dt = 0.001;    % Time step
tspan = 0:dt:T; % Time vector

% Define system equations (linearized around (0,0))
F = 21.582;
G = -2;
pendulum_system = @(state) [ 
    state(2);                   % d(theta)/dt = theta_dot
    F * state(1) + G * 0        % d(theta_dot)/dt = F*theta + G*u (u = 0)
];

% Runge-Kutta 4 function
rk4 = @(f, y, dt) (y + (dt/6) * (f(y) + 2*f(y + (dt/2) * f(y)) + 2*f(y + (dt/2) * f(y + (dt/2) * f(y))) + f(y + dt * f(y + (dt/2) * f(y + (dt/2) * f(y))))));

% Initial condition (theta = 10 degrees, theta_dot = 0)
state = [10 * pi / 180; 0];
states = zeros(length(tspan), 2);
states(1, :) = state';

% Solve using RK4
for i = 2:length(tspan)
    state = rk4(pendulum_system, state, dt);
    states(i, :) = state';
end

% Extract theta and theta_dot
theta = states(:,1);
theta_dot = states(:,2);

% Plot theta vs. time
figure;
plot(tspan, theta, 'b-', 'LineWidth', 2);
xlabel('Time (s)');
ylabel('\theta (rad)');
title('Theta vs. Time (Linearized around (0,0))');
grid on;

% Plot theta_dot vs. time
figure;
plot(tspan, theta_dot, 'r-', 'LineWidth', 2);
xlabel('Time (s)');
ylabel('\theta dot (rad/s)');
title('Theta Dot vs. Time (Linearized around (0,0))');
grid on;
