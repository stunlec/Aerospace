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

if ~ismember(0.25, x)
    x = sort([x, 0.25]);
end
if ~ismember(0.25, y)
    y = sort([y, 0.25]);
end
[X, Y] = meshgrid(x, y);

% Grid spacing
dx = x(2) - x(1);
dy = y(2) - y(1);

% n values to analyze
terms = [2, 4, 6];

strain_energy = zeros(size(terms));

for idx = 1:length(terms)
    n_max = terms(idx);
    w = zeros(size(X));

    % Initialize second derivatives
    w_xx = zeros(size(X));
    w_yy = zeros(size(X));
    w_xy = zeros(size(X));

    % Double summation series solution
    for k = 1:2:n_max
        for l = 1:2:n_max
            %q_kl = 4*a*b*q*((sin(pi*k/2))^2)*((sin(pi*l/2))^2)/((pi^2)*k*l);
            q_kl = q*a*b*(1-cos(l*pi))*(1-cos(k*pi))/(k*l*(pi^2));
            denom = (((k*pi/a)^2)+((l*pi/b)^2))^2;
            alpha_kl = 4*q_kl/(D*a*b*denom);

            sin_kx = sin(k * pi * X / a);
            sin_ly = sin(l * pi * Y / b);
            cos_kx = cos(k * pi * X / a);
            cos_ly = cos(l * pi * Y / b);

            % Deflection
            w = w + alpha_kl * sin_kx .* sin_ly;

            % Second derivatives
            w_xx = w_xx - alpha_kl * (k^2 * pi^2 / a^2) * sin_kx .* sin_ly;
            w_yy = w_yy - alpha_kl * (l^2 * pi^2 / b^2) * sin_kx .* sin_ly;
            w_xy = w_xy + alpha_kl * (k * l * pi^2 / (a * b)) * cos_kx .* cos_ly;
        end
    end

    % Compute strain energy
    integrand = D * (0.5 * (w_xx + neu * w_yy) .* w_xx + ...
                     0.5 * (w_yy + neu * w_xx) .* w_yy + ...
                     (1 - neu) * w_xy.^2);

    strain_energy(idx) = sum(integrand, 'all') * dx * dy; % Proper integration step

    fprintf('Strain energy for n = %d is: %e\n', n_max, strain_energy(idx));
end

figure;
plot(terms, strain_energy, '-o', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'r');
grid on;
xlabel('n values');
ylabel('Strain Energy (J)');
title('Strain Energy (U) vs. n');
