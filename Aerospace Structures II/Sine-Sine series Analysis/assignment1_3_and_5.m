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

% n values to analyze
terms = [2, 4, 6];

q_yield_values = zeros(size(terms));

for n_idx = 1:length(terms)
    n_max = terms(n_idx);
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
            w_xx = w_xx - alpha_kl * (k * pi / a)^2. * sin_kx .* sin_ly;
            w_yy = w_yy - alpha_kl * (l * pi / b)^2. * sin_kx .* sin_ly;
            w_xy = w_xy - alpha_kl * (k * l * pi^2 / (a * b)) * cos_kx .* cos_ly;
        end
    end

    % Compute stress components using provided formulas
    sigma_xx = -(E / (1 - neu^2)) * z .* (w_xx + neu * w_yy);
    sigma_yy = -(E / (1 - neu^2)) * z .* (w_yy + neu * w_xx);
    sigma_xy = -(E / (1 + neu)) * z .* w_xy;
    

    % Compute von Mises stress using given formula
    sigma_vm = sqrt(0.5 * ((sigma_xx - sigma_yy).^2 + sigma_yy.^2 + sigma_xx.^2) + 3 * sigma_xy.^2);
    
    [sigma_vm_max,idx_max]= max(sigma_vm(:));
    [row_max, col_max] = ind2sub(size(w), idx_max);
    x_max = X(row_max, col_max);
    y_max = Y(row_max, col_max);

    fprintf("Max sigma_vm for n = %d is : %d at location (%d, %d)\n", n_max, sigma_vm_max, x_max, y_max);
    % Yielding load
    
    q_yield = (sigma_yield / sigma_vm_max)*1000;
    q_yield_values(n_idx) = q_yield;
    % Print results
    fprintf('   For n = %d, q_yield = %.2f N/m^2\n', n_max, q_yield);

    % Plot von Mises stress contour for each n value
    figure;
    contourf(X, Y, sigma_vm, 20, 'LineColor', 'none');
    colorbar;
    xlabel('x (m)'); ylabel('y (m)'); 
    title(['Von Mises Stress Contour for n = ', num2str(n_max)]);

   
end

%Plot q_yield vs n
figure;
plot(terms, q_yield_values, '-o', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'r');
grid on;
xlabel('n values');
ylabel('q_{yield} (N/m^2)');
title('Yielding Load q_{yield} vs. n');
