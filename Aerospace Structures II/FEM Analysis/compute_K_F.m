function [K, F] = compute_K_F(a1, a2, b1, b2, D, neu)
    % Helper code that takes elemental plate x, y limits, flexural rigidity
    % and neu and returns Stiffness (K) and Force matrix (F) of that element
    % Define constants
    qz = 1000; % Uniform load (N/m^2)

    % Symbolic variables
    syms x y

    % Updated basis functions in x direction
    N_x = {@(x) 16 * (x - a2)^2 * (1 + 8*(x - a1)), ...
           @(x) 16 * (x - a1)*(x - a2)^2, ...
           @(x) 16 * (x - a1)^2 * (1 - 8*(x - a2)), ...
           @(x) 16 * (x - a1)^2 * (x - a2)};

    % Updated basis functions in y direction
    N_y = {@(y) 16 * (y - b2)^2 * (1 + 8*(y - b1)), ...
           @(y) 16 * (y - b1)*(y - b2)^2, ...
           @(y) 16 * (y - b1)^2 * (1 - 8*(y - b2)), ...
           @(y) 16 * (y - b1)^2 * (y - b2)};

    % Create 16x1 vector of combined functions
    combined_functions = cell(16, 1);
    for i = 1:4
        for j = 1:4
            I = 4*(i-1) + j;
            combined_functions{I} = N_x{i}(x) * N_y{j}(y);
        end
    end

    % Initialize stiffness matrix K and force vector F
    K = zeros(16, 16);
    F = zeros(16, 1);

    % Compute stiffness matrix
    for I = 1:16
        for J = 1:16
            phi_i = combined_functions{I};
            phi_j = combined_functions{J};

            phi_i_xx = diff(diff(phi_i, x), x);
            phi_i_yy = diff(diff(phi_i, y), y);
            phi_i_xy = diff(diff(phi_i, x), y);

            phi_j_xx = diff(diff(phi_j, x), x);
            phi_j_yy = diff(diff(phi_j, y), y);
            phi_j_xy = diff(diff(phi_j, x), y);

            integrand = D * (phi_j_xx * phi_i_xx + phi_j_yy * phi_i_yy + ...
                             neu * (phi_j_yy * phi_i_xx + phi_i_yy * phi_j_xx) + ...
                             2 * (1 - neu) * phi_j_xy * phi_i_xy);

            K(I, J) = double(int(int(integrand, x, a1, a2), y, b1, b2));
        end
    end

    % Compute force vector
    for I = 1:16
        phi_i = combined_functions{I};
        F(I) = double(int(int(qz * phi_i, x, a1, a2), y, b1, b2));
    end

end
