% Clear workspace and command window
clear all;
close all;
clc;

% Define the transfer function G(s) = (10*s^2 + 101*s + 10) / (s^3 + 201*s^2 + 10200*s + 10000)
s = tf('s');
G = (10*s^2 + 101*s + 10) / (s^3 + 201 * s^2 + 10200*s + 10000);

% Display the transfer function
disp('Transfer Function:');


% Generate Bode plot with custom frequency range
w = logspace(-2, 5, 1000);  % Frequency range from 10^-2 to 10^5 rad/s
figure;
opts = bodeoptions;
opts.FreqUnits = 'rad/s';      % Display frequency in rad/s
opts.Grid = 'on';              % Turn grid on
opts.PhaseMatching = 'on';     % Ensure phase continuity
bode(G, w, opts);
title('Bode Plot of G(s) = G(s) = (10*s^2 + 101*s + 10) / (s^3 + 201*s^2 + 10200*s + 10000)');

% Optional: Calculate and display gain and phase margins
[Gm, Pm, Wcg, Wcp] = margin(G);
fprintf('Gain Margin: %.2f dB\n', 20*log10(Gm));
fprintf('Phase Margin: %.2f degrees\n', Pm);
fprintf('Phase Crossover Frequency: %.2f rad/s\n', Wcp);
fprintf('Gain Crossover Frequency: %.2f rad/s\n', Wcg);
