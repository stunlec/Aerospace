clc; clear; close all;

% Given Data
a = 0.5;   % m
b = 0.5;   % m
h = 4e-3;  % m
E = 200e9; % Pa
neu = 0.3;
q = 1000;  % N/m^2
sigma_yield = 450e6;  % Yield stress in Pa

% Define z as half-thickness (outer fiber, top/bottom surface)
z = h / 2;  

% Define Flexural Rigidity
D = (E * h^3) / (12 * (1 - neu^2));

% Define grid for plotting
x = linspace(0, a, 50);
y = linspace(0, b, 50);
[X, Y] = meshgrid(x, y);

% n values to analyze
terms = [2, 4, 6];
q_yield_values = zeros(size(terms));

for n_idx = 1:length(terms)
    n_max = terms(n_idx);
    w_xx = zeros(size(X));
    w_yy = zeros(size(X));
    w_xy = zeros(size(X));

    % Double summation series solution
    for k = 1:2:n_max
        for l = 1:2:n_max
            q_kl = q*a*b*(1-cos(l*pi))*(1-cos(k*pi))/(k*l*(pi^2));
            denom = (((k*pi/a)^2)+((l*pi/b)^2))^2;
            alpha_kl = 4*q_kl/(D*a*b*denom);

            sin_kx = sin(k * pi * X / a);
            sin_ly = sin(l * pi * Y / b);
            cos_kx = cos(k * pi * X / a);
            cos_ly = cos(l * pi * Y / b);

            % Second derivatives
            w_xx = w_xx - alpha_kl * (k * pi / a)^2. * sin_kx .* sin_ly;
            w_yy = w_yy - alpha_kl * (l * pi / b)^2. * sin_kx .* sin_ly;
            w_xy = w_xy - alpha_kl * (k * l * pi^2 / (a * b)) * cos_kx .* cos_ly;
        end
    end

    % Compute stress components
    sigma_xx = -(E / (1 - neu^2)) * z .* (w_xx + neu * w_yy);
    sigma_yy = -(E / (1 - neu^2)) * z .* (w_yy + neu * w_xx);
    sigma_xy = -(E / (1 + neu)) * z .* w_xy;
    
    % Compute von Mises stress
    sigma_vm = sqrt(0.5 * ((sigma_xx - sigma_yy).^2 + sigma_yy.^2 + sigma_xx.^2) + 3 * sigma_xy.^2);
    sigma_vm_max = max(sigma_vm(:));

    % Yielding load
    q_yield_values(n_idx) = (sigma_yield / sigma_vm_max) * 1000;

    fprintf('Yielding load for n = %d is: %d \n', n_idx, q_yield_values(n_idx));
end

% Plot q_yield vs n
figure;
plot(terms, q_yield_values, '-o', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'r');
grid on;
xlabel('n values');
ylabel('q_{yield} (N/m^2)');
title('Yielding Load q_{yield} vs. n');
