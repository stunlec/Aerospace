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

% Define system of equations
pendulum_system = @(state) [
    state(2); 
    ((sin(state(1)) * (-(m*L*(state(2)^2)*cos(state(1))) + (Mc+m)*g)) - cos(state(1))) / (L * (Mc + m*(sin(state(1))^2)))
];

% Runge-Kutta 4 method function
rk4 = @(f, y, dt) ( y + (dt/6) * (f(y) + 2*f(y + (dt/2) * f(y)) ...
    + 2*f(y + (dt/2) * f(y + (dt/2) * f(y))) + f(y + dt * f(y + (dt/2) * f(y + (dt/2) * f(y))))));

% Initial conditions (Stable: theta = 0, Unstable: theta = pi)
init_conditions = [0; 0];  % (theta, theta_dot)
init_conditions_unstable = [pi; 0];

% Preallocate state arrays
states = zeros(length(tspan), 2);
states2 = zeros(length(tspan), 2);

% Set initial states
states(1, :) = init_conditions';
states2(1, :) = init_conditions_unstable';

% Compute RK4 for stable equilibrium
for i = 2:length(tspan)
    states(i, :) = rk4(pendulum_system, states(i-1, :)', dt)';
end

% Compute RK4 for unstable equilibrium
for i = 2:length(tspan)
    states2(i, :) = rk4(pendulum_system, states2(i-1, :)', dt)';
end

% Plot theta vs time for stable equilibrium
figure;
plot(tspan, states(:,1), 'b-', 'LineWidth', 2);
xlabel('Time (s)');
ylabel('\theta (rad)');
title('Theta vs Time at (2n\pi, 0)');
grid on;

% Plot theta_dot vs time for stable equilibrium
figure;
plot(tspan, states(:,2), 'r-', 'LineWidth', 2);
xlabel('Time (s)');
ylabel('\theta dot (rad/s)');
title('Theta Dot vs Time at (2n\pi, 0)');
grid on;

% Plot theta vs time for unstable equilibrium
figure;
plot(tspan, states2(:,1), 'b-', 'LineWidth', 2);
xlabel('Time (s)');
ylabel('\theta (rad)');
title('Theta vs Time at ((2n+1)\pi, 0)');
grid on;

% Plot theta_dot vs time for unstable equilibrium
figure;
plot(tspan, states2(:,2), 'r-', 'LineWidth', 2);
xlabel('Time (s)');
ylabel('\theta dot (rad/s)');
title('Theta Dot vs Time at ((2n+1)\pi, 0)');
grid on;
