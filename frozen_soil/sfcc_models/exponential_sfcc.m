clear; clc; close all;

%% Parameters
Tf = 273.15;          % Freezing temperature [K]
Swres = 0.05;         % Residual liquid water saturation [-]
W = 0.5;              % Smoothing parameter [K]

% Hydraulic parameters
k_int = 1.3e-10;      % Intrinsic permeability [m^2]
rho_w = 1000;         % Water density [kg/m^3]
g = 9.81;             % Gravity [m/s^2]
mu = 1.793e-3;        % Dynamic viscosity [Pa.s]

% Impedance factor for relative permeability
Omega = 10;           % Impedance factor [-]

%% Temperature range
T = linspace(263.15, 278.15, 1000);   % Temperature [K]
Tc = T - 273.15;                      % Temperature [degC]

%% Initialize variables
Sw = ones(size(T));
dSw_dT = zeros(size(T));

%% Water saturation Sw(T)
frozen = T < Tf;

Sw(frozen) = (1 - Swres) .* exp(-((T(frozen) - Tf)./W).^2) + Swres;

%% Analytical derivative dSw/dT
dSw_dT(frozen) = ...
    (1 - Swres) .* exp(-((T(frozen) - Tf)./W).^2) .* ...
    (-2 .* (T(frozen) - Tf) ./ W^2);

%% Relative permeability kr(T)
kr_raw = 10.^(-Omega .* (1 - Sw));
kr = max(1e-6, kr_raw);

%% Hydraulic conductivity Kw(T)
Kw_sat = k_int * rho_w * g / mu;   % Saturated hydraulic conductivity [m/s]
Kw = kr .* Kw_sat;

%% Display saturated hydraulic conductivity
fprintf('Saturated hydraulic conductivity Kw_sat = %.4e m/s\n', Kw_sat);

%% Plot Sw(T)
figure;
plot(Tc, Sw, 'LineWidth', 2);
xlabel('Temperature, T - 273.15 [^{\circ}C]');
ylabel('Water saturation, S_w [-]');
title('Water Saturation Curve');
grid on;
xline(0, '--', 'T_f');

%% Plot derivative dSw/dT
figure;
plot(Tc, dSw_dT, 'LineWidth', 2);
xlabel('Temperature, T - 273.15 [^{\circ}C]');
ylabel('dS_w/dT [1/K]');
title('Derivative of Water Saturation with Respect to Temperature');
grid on;
xline(0, '--', 'T_f');

%% Plot relative permeability kr(T)
figure;
semilogy(Tc, kr, 'LineWidth', 2);
xlabel('Temperature, T - 273.15 [^{\circ}C]');
ylabel('Relative permeability, k_r [-]');
title('Relative Permeability Curve');
grid on;
xline(0, '--', 'T_f');

%% Plot hydraulic conductivity Kw(T)
figure;
semilogy(Tc, Kw, 'LineWidth', 2);
xlabel('Temperature, T - 273.15 [^{\circ}C]');
ylabel('Hydraulic conductivity, K_w [m/s]');
title('Hydraulic Conductivity Curve');
grid on;
xline(0, '--', 'T_f');

%% Combined figure
figure;

subplot(2,2,1)
plot(Tc, Sw, 'LineWidth', 2);
xlabel('T - 273.15 [^{\circ}C]');
ylabel('S_w [-]');
title('Water Saturation');
grid on;
xline(0, '--');

subplot(2,2,2)
plot(Tc, dSw_dT, 'LineWidth', 2);
xlabel('T - 273.15 [^{\circ}C]');
ylabel('dS_w/dT [1/K]');
title('Derivative of S_w');
grid on;
xline(0, '--');

subplot(2,2,3)
semilogy(Tc, kr, 'LineWidth', 2);
xlabel('T - 273.15 [^{\circ}C]');
ylabel('k_r [-]');
title('Relative Permeability');
grid on;
xline(0, '--');

subplot(2,2,4)
semilogy(Tc, Kw, 'LineWidth', 2);
xlabel('T - 273.15 [^{\circ}C]');
ylabel('K_w [m/s]');
title('Hydraulic Conductivity');
grid on;
xline(0, '--');