% Material and loading parameters
E = 200e9;       % Young's Modulus in Pascals
neu = 0.3;       % Poisson's ratio
qz = 1000;       % Uniform load in N/m^2
D = 1172.16;     % Flexural rigidity (Pa-m^3)
h = 4e-3;        % Plate thickness (m)
sigma_yield = 450e6; % Yielding stress (N/m^2)
z = h / 2;       % Plate mid-plane

% Storage for stiffness matrices and force vectors
K_elements = cell(4, 1);
F_elements = cell(4, 1);

for elem = 1:4
    % Element domain definitions
    switch elem
        case 1
            a1 = 0;    a2 = 0.25;   b1 = 0;    b2 = 0.25;
        case 2
            a1 = 0.25; a2 = 0.5;    b1 = 0;    b2 = 0.25;
        case 3
            a1 = 0;    a2 = 0.25;   b1 = 0.25; b2 = 0.5;
        case 4
            a1 = 0.25; a2 = 0.5;    b1 = 0.25; b2 = 0.5;
    end

    % Compute element matrices
    [Kij, Fi] = compute_K_F(a1, a2, b1, b2, D, neu);

    % Store results
    K_elements{elem} = Kij;
    F_elements{elem} = Fi;
end

%%
K_global = zeros(36, 36);
F_global = zeros(36, 1);

element_dofs = {
    [1,2,3,4, 7,8,9,10, 13,14,15,16, 19,20,21,22],     % Element 1
    [3,4,5,6, 9,10,11,12,15,16,17,18,21,22,23,24],     % Element 2
    [13,14,15,16,19,20,21,22,25,26,27,28,31,32,33,34], % Element 3
    [15,16,17,18,21,22,23,24,27,28,29,30,33,34,35,36]  % Element 4
};

for e = 1:4
    Ke = K_elements{e};
    Fe = F_elements{e};
    map = element_dofs{e};
    
    for i = 1:16
        for j = 1:16
            K_global(map(i), map(j)) = K_global(map(i), map(j)) + Ke(i, j);
        end
        F_global(map(i)) = F_global(map(i)) + Fe(i);
    end
end

%%

% Enforcing zeros according to boundary condition
zero_alpha = [1, 2, 3, 4, 5, 6, 7, 13, 19, 25, 31, 26, 27, 28, 29, 30, 11, 17, 23, 35];
alpha = zeros(36,1);

for i=zero_alpha
    F_global(i) = 0;
    K_global(i,i) = 1;
    for j=1:36
        if j~=i
            F_global(j) = F_global(j)-(K_global(i,j)*alpha(i));
            K_global(i,j) = 0;
            K_global(j,i) = 0;
        end
    end
end

% Solving for alpha
alpha = K_global \ F_global;

% Symbolic variables
syms x y

% Finding global shape functions
phi_x = {@(x) 16 * (x - 0.25)^2 * (1 + 8*(x)) * heaviside(0.25-x),...
         @(x) 16 * (x)*(x - 0.25)^2 * heaviside(0.25-x),...
         @(x) 16 * ((x)^2 * (1 - 8*(x - 0.25)) * heaviside(0.25-x)) + (16 * (x - 0.5)^2 * (1 + 8*(x - 0.25)) * heaviside(x-0.25)),...
         @(x) 16 * ((x)^2 * (x - 0.25) * heaviside(0.25-x)) + (16 * (x - 0.25)*(x - 0.5)^2 * heaviside(x - 0.25)),...
         @(x) 16 * (x - 0.25)^2 * (1 - 8*(x - 0.5)) * heaviside(x - 0.25),...
         @(x) 16 * (x - 0.25)^2 * (x - 0.5) * heaviside(x-0.25)};

% Basis functions in y direction
phi_y = {@(y) 16 * (y - 0.25)^2 * (1 + 8*(y)) * heaviside(0.25-y),...
         @(y) 16 * (y)*(y - 0.25)^2 * heaviside(0.25-y),...
         @(y) 16 * ((y)^2 * (1 - 8*(y - 0.25)) * heaviside(0.25-y)) + (16 * (y - 0.5)^2 * (1 + 8*(y - 0.25)) * heaviside(y-0.25)),...
         @(y) 16 * ((y)^2 * (y - 0.25) * heaviside(0.25-y)) + (16 * (y - 0.25)*(y - 0.5)^2 * heaviside(y-0.25)),...
         @(y) 16 * (y - 0.25)^2 * (1 - 8*(y - 0.5)) * heaviside(y-0.25),...
         @(y) 16 * (y - 0.25)^2 * (y - 0.5) * heaviside(y-0.25)};

% Creating 36x1 vector of combined functions
global_functions = cell(36, 1);
for i = 1:6
    for j = 1:6
        I = 6*(i-1) + j;
        global_functions{I} = phi_x{i}(x) * phi_y{j}(y);
    end
end

% Computing final deflection w(x,y)
W = sym(0);
for i = 1:36
    W = W + alpha(i) * global_functions{i}; 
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

% Stress components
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
% Calculating at (0.25001, 0.25001) because Heaviside is ambigious at
% (0.25, 0.25)
w_xx_val = double(subs(W_xx, [x, y], [0.25001, 0.25001]));
w_yy_val = double(subs(W_yy, [x, y], [0.25001, 0.25001]));
w_xy_val = double(subs(W_xy, [x, y], [0.25001, 0.25001]));

z_values = linspace(-h/2, h/2, 100);

% Computing stress components for different z values
sigma_xx = -(E / (1 - neu^2)) .* z_values .* (w_xx_val + neu * w_yy_val);
sigma_yy = -(E / (1 - neu^2)) .* z_values .* (w_yy_val + neu * w_xx_val);
sigma_xy = -(E / (1 + neu)) .* z_values .* w_xy_val;

% Plot sigma_xx
subplot(1, 3, 1); hold on;
plot(sigma_xx, z_values, 'LineWidth', 2);
xlabel('\sigma_{xx} (Pa)'); ylabel('z (m)');
title('Through Thickness \sigma_{xx}');
grid on;

% Plot sigma_yy
subplot(1, 3, 2); hold on;
plot(sigma_yy, z_values, 'LineWidth', 2);
xlabel('\sigma_{yy} (Pa)'); ylabel('z (m)');
title('Through Thickness \sigma_{yy}');
grid on;

% Plot sigma_xy
subplot(1, 3, 3); hold on;
plot(sigma_xy, z_values, 'LineWidth', 2);
xlabel('\sigma_{xy} (Pa)'); ylabel('z (m)');
title('Through Thickness \sigma_{xy}');
grid on;

%% Calculating Strain Energy
strain_energy_density = D*(((W_xx+neu*W_yy)*W_xx*0.5) + ((W_yy+neu*W_xx)*W_yy*0.5) + (1-neu)*W_xy*W_xy);
sed_numeric = matlabFunction(strain_energy_density);
sed_values = sed_numeric(X, Y);

% Using steps for integrating total Strain energy
% Step sizes
dx = x_vals(2) - x_vals(1);
dy = y_vals(2) - y_vals(1);

% Numerical integration over the grid
U = sum(sed_values(:)) * dx * dy;

% Commented out this double integration calculation because of complex and
% time consuming computation
% U = double(int(int(strain_energy_density, x, 0, 0.5), y, 0, 0.5));

fprintf('Total strain energy in the plate: %.6f J\n', U);

% Strain Energy Density Contour Plot
figure;
contourf(X, Y, sed_values, 20, 'LineColor', 'none');
colorbar;
xlabel('x (m)'); ylabel('y (m)');
title('Strain Energy Density Contour');
