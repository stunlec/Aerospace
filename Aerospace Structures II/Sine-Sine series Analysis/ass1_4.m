clc; clear; close all;

% Given Data
a = 0.5;   % m
b = 0.5;   % m
h = 4e-3;  % m
E = 200e9; % Pa
neu = 0.3;
q = 1000;  % N/m^2

% Flexural Rigidity
D = (E * h^3) / (12 * (1 - neu^2));

% Center point
xc = 0.25;  
yc = 0.25;

% Define thickness positions (from -h/2 to h/2)
z_values = linspace(-h/2, h/2, 100);

% n values to analyze
terms = [2, 4, 6];

% Initialize figure
figure; hold on;
colors = ['r', 'g', 'b']; % Colors for different n-values

for idx = 1:length(terms)
    n_max = terms(idx);

    % Initialize w derivatives
    w_xx = 0;
    w_yy = 0;
    w_xy = 0;

    % Compute second derivatives at center (xc, yc)
    for k = 1:n_max
        for l = 1:n_max
            q_kl = 4*a*b*q*((sin(pi*k/2))^2)*((sin(pi*l/2))^2)/((pi^2)*k*l);
            %q_kl = q*a*b*(1-cos(l*pi))*(1-cos(k*pi))/(k*l*(pi^2));
            denom = (((k*pi/a)^2)+((l*pi/b)^2))^2;
            alpha_kl = 4*q_kl/(D*a*b*denom);

            sin_kx = sin(k * pi * xc / a);
            sin_ly = sin(l * pi * yc / b);
            cos_kx = cos(k * pi * xc / a);
            cos_ly = cos(l * pi * yc / b);

            w_xx = w_xx - alpha_kl * (k^2 * pi^2 / a^2) * sin_kx * sin_ly;
            w_yy = w_yy - alpha_kl * (l^2 * pi^2 / b^2) * sin_kx * sin_ly;
            w_xy = w_xy + alpha_kl * (k * l * pi^2 / (a * b)) * cos_kx * cos_ly;
        end
    end

    % Compute stress components for different z values
    sigma_xx = -(E / (1 - neu^2)) .* z_values .* (w_xx + neu * w_yy);
    sigma_yy = -(E / (1 - neu^2)) .* z_values .* (w_yy + neu * w_xx);
    sigma_xy = -(E / (1 + neu)) .* z_values .* w_xy;

    % Plot sigma_xx
    subplot(1, 3, 1); hold on;
    plot(sigma_xx, z_values, colors(idx), 'LineWidth', 2);
    xlabel('\sigma_{xx} (Pa)'); ylabel('z (m)');
    title('Through Thickness \sigma_{xx}');
    grid on;

    % Plot sigma_yy
    subplot(1, 3, 2); hold on;
    plot(sigma_yy, z_values, colors(idx), 'LineWidth', 2);
    xlabel('\sigma_{yy} (Pa)'); ylabel('z (m)');
    title('Through Thickness \sigma_{yy}');
    grid on;

    % Plot sigma_xy
    subplot(1, 3, 3); hold on;
    plot(sigma_xy, z_values, colors(idx), 'LineWidth', 2);
    xlabel('\sigma_{xy} (Pa)'); ylabel('z (m)');
    title('Through Thickness \sigma_{xy}');
    grid on;
end

% Add legends
subplot(1, 3, 1); legend('n=2', 'n=4', 'n=6');
subplot(1, 3, 2); legend('n=2', 'n=4', 'n=6');
subplot(1, 3, 3); legend('n=2', 'n=4', 'n=6');
