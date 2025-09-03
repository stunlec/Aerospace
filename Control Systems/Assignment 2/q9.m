close all;
 % System matrices
 A = [-1.7, 50, 260;
      0.22, -1.4, -32;
      0, 0, -12];
 Ad = [-10.1, 35, 150;
       0.1, -1.1, -21;
       0, 0, -8];
 B = [-272; 0; 14];
 F = [0.02, 0.1; -0.0035, 0.004; 0, 0];
 % Noise gain
 Kn = [-0.0000735, -0.000367];
 rank_A_Ad = rank(A-Ad);
 disp('rank of A-Ad is ');
 disp(rank_A_Ad);
 disp(A-Ad);
 % Pole placement
 poles = [-1-1i; -1+1i; -1];
 K = place(A, B, poles);
 disp('K :');
 disp(K);
 % Feedforward gain Kr
 Kr = (pinv(B) * (A-Ad)); % Row vector
 disp("Kr :");
 disp(Kr);
 % Initial conditions
 X = [0.01; 0.02; 0.03];      
Xd = [0; 0.04; 0.05];     
% Time setup
 dt = 0.05;
 T = 50;
 t = 0:dt:T;
 N = length(t);
 % Storage
 X_hist = zeros(3, N);
 Xd_hist = zeros(3, N);
 loss = zeros(1, N);
 % Initialize
 X_hist(:,1) = X;
 Xd_hist(:,1) = Xd;
 X_simple(:,1) = X;
 X_new_simple = X;
 % Simulation loop
 % Initial system state
 % Initial desired state
 
for i = 2:N
    Xn = [1e-5 * sin(100*t(i)); 2e-6 * sin(100*t(i))];
    u = -K*(X-Xd) - Kr*Xd - Kn*Xn;
    u_simple = -K*X_new_simple;
    X_dot_simple = A*X_new_simple + B*u_simple;
    X_new_simple = X_new_simple + dt*X_dot_simple;
    X_dot = A*X + B*u;
    Xd_dot = Ad * Xd;
    X = X + dt * X_dot;
    Xd = Xd + dt * Xd_dot;
    X_simple(:,i) = X_new_simple;
    X_hist(:,i) = X;
    Xd_hist(:,i) = Xd;
    loss(i) = norm(X - Xd);
 end
 % Plot 1: System vs Desired States (Magenta)
 figure;
 plot(t, X_hist(1,:), 'g', ...
     t, X_hist(2,:), 'r', ...
     t, X_hist(3,:), 'r');
 legend('X1','X2','X3');
 xlabel('Time (s)');
 ylabel('States');
 title('System tracking with random initialization');
 grid on;
 % Plot 1: Desired States Only (Magenta)
 figure;
 plot(t, Xd_hist(1,:), 'g--', ...
     t, Xd_hist(2,:), 'r:', ...
     t, Xd_hist(3,:), 'r-.');
 legend('Xd1','Xd2','Xd3');
 xlabel('Time (s)');
 ylabel('Desired States');
 title('Desired States behavior Over Time for random initialization');
 grid on;
 % Plot 1: Desired States Only (Magenta)
 figure;
 plot(t, X_simple(1,:), 'g--', ...
     t, X_simple(2,:), 'r:', ...
     t, X_simple(3,:), 'r-.');
 legend('Xd1','Xd2','Xd3');
 xlabel('Time (s)');
 ylabel('normal States');
 title('System behavior without being tracked');
 grid on;

% Plot 2: Tracking Error (Red)
 figure;
 plot(t, X_hist(1,:) - Xd_hist(1,:), 'r', ...
     t, X_hist(2,:) - Xd_hist(2,:), 'r', ...
     t, X_hist(3,:) - Xd_hist(3,:), 'r');
 legend('X1-Xd1','X2-Xd2','X3-Xd3');
 xlabel('Time (s)');
 ylabel('Error');
 title('Tracking Error');
 grid on;
 % Initial conditions
 X = [0, 0, 0]';      
Xd = [0, 0, 0]';     
% Time setup
 dt = 0.03;
 T = 30;
 t = 0:dt:T;
 N = length(t);
 % Initial system state
 % Initial desired state
 % Storage
 X_hist = zeros(3, N);
 Xd_hist = zeros(3, N);
 loss = zeros(1, N);
 % Initialize
 X_hist(:,1) = X;
 Xd_hist(:,1) = Xd;
 X_simple(:,1) = X;
 X_new_simple = X;
 % Simulation loop
 for i = 2:N
    Xn = [1e-5 * sin(100*t(i)); 2e-6 * sin(100*t(i))];
    u = -K*(X-Xd) - Kr*Xd - Kn*Xn;
    u_simple = -K*X_new_simple;
    X_dot_simple = A*X_new_simple + B*u_simple;
    X_new_simple = X_new_simple + dt*X_dot_simple;
    X_dot = A*X + B*u;
    Xd_dot = Ad * Xd;
    X = X + dt * X_dot;

    Xd = Xd + dt * Xd_dot;
    X_simple(:,i) = X_new_simple;
    X_hist(:,i) = X;
    Xd_hist(:,i) = Xd;
    loss(i) = norm(X - Xd);
 end
 % Plot 1: System vs Desired States (Magenta)
 figure;
 plot(t, X_hist(1,:), 'g', ...
     t, X_hist(2,:), 'r', ...
     t, X_hist(3,:), 'r');
 legend('X1','X2','X3');
 xlabel('Time (s)');
 ylabel('States');
 title('Zero state tracking');
 grid on;
 % Plot 2: Tracking Error (Red)
 figure;
 plot(t, X_hist(1,:) - Xd_hist(1,:), 'r', ...
     t, X_hist(2,:) - Xd_hist(2,:), 'r', ...
     t, X_hist(3,:) - Xd_hist(3,:), 'r');
 legend('X1-Xd1','X2-Xd2','X3-Xd3');
 xlabel('Time (s)');
 ylabel('Error');
 title('Tracking Error');
 grid on;