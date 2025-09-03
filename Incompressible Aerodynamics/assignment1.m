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

figure;
plot(0.5 - X, Y);
title('Zeta Plane');
hold on
xline(X(Max_Thickness_angle_degree));
hold off
