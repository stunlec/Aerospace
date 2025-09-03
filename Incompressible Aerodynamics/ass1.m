
e = 0.050;
beta = 0;
alpha = 9;
theta = linspace(1, 360, 360);
X = zeros(1,length(theta));
Y = zeros(1,length(theta));
 
for i = 1:length(theta)
    X(i) = 0.5 * cosd(i);
    Y(i) = 0.5 * (((e) * (1 + cosd(i)) * sind(i)) + (pi / 180) * beta * sind(i) * sind(i));
end


thickness = zeros(1, 180);
for i = 1:180
    thickness(i) = Y(i) - Y(360 - i);
end

max_thickness = max(thickness);
Max_Thickness_angle_degree = theta(thickness == max_thickness);



camber = zeros(1,length(theta));
for i = 1:length(theta)
    index = mod(360 - i, length(theta)) + 1; 
    camber(i) = (Y(i) + Y(index)) / 2;
end
camber_percent = camber*100;
Max_Camber = max(camber_percent);
disp(Max_Camber);

% Location of max camber from Airfoil's leading edge
idx_max_camber = find(camber_percent == Max_Camber);
X_max_camber = idx_max_camber(1)/180;

X_NACA = naca0006(:,1);
Y_NACA = naca0006(:,2);

% Calculating Cp
r = zeros(1,length(theta));
for i = 1:length(theta)
    r(i) = 1-((-e)*(1+cosd(i))+(pi/180)*beta*sind(i));
end
W = zeros(1,length(theta));
for i = 1:length(theta)
    W(i) = 2*(sind(i+(alpha+beta)) + sind(alpha+beta))/((1-2*(r(i)^2)*cosd(2*i)+(r(i)^4)))^0.5;
end

Cp = zeros(1,length(theta));
for i = 1:length(theta)
    Cp(i) = 1 - (W(i)^2);
end

% Stagnation point comes at two points one where W = 0 or Cp = 1 and
% another at trailing edge or theta = 180
theta_stag = theta(Cp==1);
disp(Y(theta_stag));


figure;
plot(0.5 - X, Y);
title('Zeta Plane');
hold on
xline(X(Max_Thickness_angle_degree));
plot(X_NACA,Y_NACA);
hold off
legend;
figure;
plot(0.5-X,-Cp);
xlabel('x/c');
ylabel('Cp');
title('Cp distribution');
hold on
plot(0.5-X(theta_stag), -Cp(theta_stag));
plot(0.5-X(180),Y(180));
hold off
