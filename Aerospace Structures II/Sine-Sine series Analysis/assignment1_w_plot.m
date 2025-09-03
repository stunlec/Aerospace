clc; clear; close all;

% Plate properties
a = 0.5; % Length in x-direction (m)
b = 0.5; % Length in y-direction (m)
h = 4e-3; % Thickness (m)
E = 200e9; % Young's modulus (Pa)
neu = 0.3; % Poisson's ratio
q = 1000; % Uniform load (N/m^2)

% Flexural rigidity
D = (E * h^3) / (12 * (1 - neu^2));

% Resolution for the grid
x_vals = linspace(0, a, 50);
y_vals = linspace(0, b, 50);

if ~ismember(0.25, x_vals)
    x_vals = sort([x_vals, 0.25]);
end
if ~ismember(0.25, y_vals)
    y_vals = sort([y_vals, 0.25]);
end

% Center point
xc = 0.25;
yc = 0.25;

[X, Y] = meshgrid(x_vals, y_vals);

% Maximum number of terms for the series solution
terms = [2, 4, 6];

% Loop over n = 2, 4, 6
for n_idx = 1:length(terms)
    n_max = terms(n_idx);
    w = zeros(size(X));
    
    % Double Fourier series
    for k = 1:n_max
        for l = 1:n_max
            % Coefficient W_mn
            q_kl = q*a*b*(1-cos(l*pi))*(1-cos(k*pi))/(k*l*(pi^2));
            denom = (((k*pi/a)^2)+((l*pi/b)^2))^2;
            alpha_kl = 4*q_kl/(D*a*b*denom);
            
            % Contribution to deflection
            w = w + alpha_kl * sin(k * pi * X / a) .* sin(l * pi * Y / b);
        end
    end
    
    % Find max deflection and its coordinates
    [w_max, idx_max] = max(w(:));
    [row_max, col_max] = ind2sub(size(w), idx_max);
    x_max = X(row_max, col_max);
    y_max = Y(row_max, col_max);

    % Compute deflection at center
    w_center = 0;
    for k = 1:n_max
        for l = 1:n_max
            q_kl = q * a * b * (1 - cos(l * pi)) * (1 - cos(k * pi)) / (k * l * (pi^2));
            denom = (((k*pi/a)^2)+((l*pi/b)^2))^2;
            alpha_kl = 4*q_kl/(D*a*b*denom);
            
            % Contribution to deflection
            w_center = w_center + alpha_kl * sin(k * pi * xc / a) .* sin(l * pi * yc / b);
        end
    end

    % Print results
    fprintf('For n = %d:\n', n_max);
    fprintf('   Max Deflection = %.6e m at (%.3f, %.3f)\n', w_max, x_max, y_max);
    fprintf('   Deflection at center (0.25,0.25) = %.6e m\n\n', w_center);

    % 3D Plot deflection
    figure;
    surf(X, Y, w);
    title(['Deflection of Simply Supported Plate (n = ', num2str(n_max), ')']);
    xlabel('x (m)');
    ylabel('y (m)');
    zlabel('Deflection w (m)');
    colorbar;
    shading interp;
    grid on;

    % 2D Contour plot deflection
    figure;
    contourf(X, Y, w, 30); % 30 contour levels for smooth visualization
    colorbar;
    title(['Contour Plot of Deflection (n = ', num2str(n_max), ')']);
    xlabel('x (m)');
    ylabel('y (m)');
    grid on;

end
