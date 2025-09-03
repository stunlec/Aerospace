clc; clear; close all;

% Define constants
qz = 1000; % Uniform load (N/m^2)
E = 200e9; % Elasticity modulus (Pa)
neu = 0.3; % Poisson's ratio
D = 1172.16; % Flexural rigidity (Pa-m^3)
h = 4e-3; % Plate thickness (m)
sigma_yield = 450e6; % Yielding stress (N/m^2)
z = h / 2; % Plate mid-plane

% Symbolic variables
syms x y

% Basis functions in x direction
phi_x = {@(x) 4*((x-0.5)^2)*(1+4*x), @(x) 4*x*((x-0.5)^2),...
         @(x) 4*(x^2)*(1-4*(x-0.5)), @(x) 4*(x^2)*(x-0.5),...
         @(x) 4*(x^2)*((x-0.5)^2), @(x) 4*(x^2)*((x-0.5)^2)*(x-0.25)};

% Basis functions in y direction
phi_y = {@(y) 4*((y-0.5)^2)*(1+4*y), @(y) 4*y*((y-0.5)^2),...
         @(y) 4*(y^2)*(1-4*(y-0.5)), @(y) 4*(y^2)*(y-0.5),...
         @(y) 4*(y^2)*((y-0.5)^2), @(y) 4*(y^2)*((y-0.5)^2)*(y-0.25)};

% Creating 36x1 vector of combined functions
combined_functions = cell(36, 1);
for i = 1:6
    for j = 1:6
        I = 6*(i-1) + j;
        combined_functions{I} = phi_x{i}(x) * phi_y{j}(y);
    end
end

% Initializing Kij matrix
Kij = zeros(36, 36);

% Computing stiffness matrix Kij
for I = 1:36
    for J = 1:36
        phi_i = combined_functions{I};
        phi_j = combined_functions{J};
        
        % Computing second derivatives
        phi_i_xx = diff(diff(phi_i, x), x);
        phi_i_yy = diff(diff(phi_i, y), y);
        phi_i_xy = diff(diff(phi_i, x), y);
        
        phi_j_xx = diff(diff(phi_j, x), x);
        phi_j_yy = diff(diff(phi_j, y), y);
        phi_j_xy = diff(diff(phi_j, x), y);
        
        integrand = D * (phi_j_xx * phi_i_xx + phi_j_yy * phi_i_yy + ...
                         neu * (phi_j_yy * phi_i_xx + phi_i_yy * phi_j_xx) + ...
                         2 * (1 - neu) * phi_j_xy * phi_i_xy);
        
        % Integrating over area A ([0, 0.5] x [0, 0.5])
        Kij(I, J) = double(int(int(integrand, x, 0, 0.5), y, 0, 0.5));
    end
end

% Computing force vector Fi
Fi = zeros(36, 1);

for I = 1:36
    phi_i = combined_functions{I};
    Fi(I) = double(int(int(qz * phi_i, x, 0, 0.5), y, 0, 0.5));
end

% Enforcing zeros according to boundary condition
zero_alpha = [1, 2, 3, 4, 5, 6, 7, 9, 13, 14, 15, 16, 17, 18, 19, 21, 25, 27, 31, 33];
alpha = zeros(36,1);

for i=zero_alpha
    Fi(i) = 0;
    Kij(i,i) = 1;
    for j=1:36
        if j~=i
            Fi(j) = Fi(j)-(Kij(i,j)*alpha(i));
            Kij(i,j) = 0;
            Kij(j,i) = 0;
        end
    end
end

% Solving for alpha
alpha = Kij \ Fi;

% Computing final deflection w(x,y)
W = sym(0);
for i = 1:36
    W = W + alpha(i) * combined_functions{i}; 
end

% Converting symbolic function to numeric function
W_numeric = matlabFunction(W, 'Vars', [x, y]);

Nx = 50; Ny = 50;
x_vals = linspace(0, 0.5, Nx);
y_vals = linspace(0, 0.5, Ny);
[X, Y] = meshgrid(x_vals, y_vals);

% Computing W(x,y) on the grid
W_values = W_numeric(X, Y);

% Computing deflection at (x = 0.25, y = 0.25)
w_025_025 = W_numeric(0.25, 0.25);
disp(['Deflection at (0.25, 0.25): ', num2str(w_025_025)]);

% Finding max deflection and corresponding coordinates
[max_deflection, max_idx] = max(W_values(:));
[max_x_idx, max_y_idx] = ind2sub(size(W_values), max_idx);
max_x = X(max_x_idx, max_y_idx);
max_y = Y(max_x_idx, max_y_idx);
disp(['Maximum Deflection: ', num2str(max_deflection), ' at (', num2str(max_x), ', ', num2str(max_y), ')']);

% Calculating double differentials of W
W_xx = diff(diff(W, x), x);
W_yy = diff(diff(W, y), y);
W_xy = diff(diff(W, x), y);

%% Deflection Plot
% 3D surface plot
figure;
surf(X, Y, W_values, 'EdgeColor', 'none');
xlabel('x (m)'); ylabel('y (m)'); zlabel('Deflection W(x,y) (m)');
title('Deflection of Simply Supported Thin Plate');
colorbar;
view(3);

% 2D contour plot
figure;
contourf(X, Y, W_values, 20);
colorbar;
xlabel('x (m)'); ylabel('y (m)');
title('Contour Plot of Plate Deflection');

%% Vom misses stress
w_xx_num = matlabFunction(W_xx, 'Vars', [x, y]);
w_xx = w_xx_num(X, Y);
w_yy_num = matlabFunction(W_yy, 'Vars', [x, y]);
w_yy = w_yy_num(X, Y);
w_xy_num = matlabFunction(W_xy, 'Vars', [x, y]);
w_xy = w_xy_num(X, Y);

% Calculating stress components
sigma_xx = -(E / (1 - neu^2)) * z .* (w_xx + neu * w_yy);
sigma_yy = -(E / (1 - neu^2)) * z .* (w_yy + neu * w_xx);
sigma_xy = -(E / (1 + neu)) * z .* w_xy;

sigma_vm = sqrt(0.5 * ((sigma_xx - sigma_yy).^2 + sigma_yy.^2 + sigma_xx.^2) + 3 * sigma_xy.^2);
%sigma_vm_numeric = matlabFunction(sigma_vm, 'Vars', [x, y]);
%sigma_vm_values = sigma_vm_numeric(X, Y);

[sigma_vm_max,idx_max]= max(sigma_vm(:));
[row_max, col_max] = ind2sub(size(W_values), idx_max);
x_max = X(row_max, col_max);
y_max = Y(row_max, col_max);

fprintf("Max sigma_vm is : %d at location (%d, %d)\n" , sigma_vm_max, x_max, y_max);

figure;
contourf(X, Y, sigma_vm, 20, 'LineColor', 'none');
colorbar;
xlabel('x (m)'); ylabel('y (m)');
title('Von Mises Stress Contour');


%% Yeilding load

q_yield = (sigma_yield / sigma_vm_max)*1000;

fprintf(' q_yield = %.2f N/m^2\n', q_yield);


%% Plotting sigma_xx, sigma_yy, sigma_xy along z at centre point

% Calculating value of double derivatives at the centre of the plate
w_xx_val = double(subs(W_xx, [x, y], [0.25, 0.25]));
w_yy_val = double(subs(W_yy, [x, y], [0.25, 0.25]));
w_xy_val = double(subs(W_xy, [x, y], [0.25, 0.25]));

z_values = linspace(-h/2, h/2, 100);

% Computing stress components for different z values
sigma_xx = -(E / (1 - neu^2)) .* z_values .* (w_xx_val + neu * w_yy_val);
sigma_yy = -(E / (1 - neu^2)) .* z_values .* (w_yy_val + neu * w_xx_val);
sigma_xy = -(E / (1 + neu)) .* z_values .* w_xy_val;

% Plot sigma_xx
figure;
plot(sigma_xx, z_values, 'LineWidth', 2);
xlabel('\sigma_{xx} (Pa)'); ylabel('z (m)');
title('Through Thickness \sigma_{xx}');

% Plot sigma_yy
figure;
plot(sigma_yy, z_values, 'LineWidth', 2);
xlabel('\sigma_{yy} (Pa)'); ylabel('z (m)');
title('Through Thickness \sigma_{yy}');


% Plot sigma_xy
figure;
plot(sigma_xy, z_values, 'LineWidth', 2);
xlabel('\sigma_{xy} (Pa)'); ylabel('z (m)');
title('Through Thickness \sigma_{xy}');


%% Calculating Strain Energy
strain_energy_density = D*(((W_xx+neu*W_yy)*W_xx*0.5) + ((W_yy+neu*W_xx)*W_yy*0.5) + (1-neu)*W_xy*W_xy);
sed_numeric = matlabFunction(strain_energy_density);
sed_values = sed_numeric(X, Y);

U = double(int(int(strain_energy_density, x, 0, 0.5), y, 0, 0.5));

fprintf('Total strain energy in the plate: %.6f J\n', U);

% Strain Energy Density Contour Plot
figure;
contourf(X, Y, sed_values, 20, 'LineColor', 'none');
colorbar;
xlabel('x (m)'); ylabel('y (m)');
title('Strain Energy Density Contour');

