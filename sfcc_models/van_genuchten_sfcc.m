clear; clc; close all;

%% Parameters
Tf = 273.15;          % Freezing temperature [K]
Lf = 3.34e5;          % Latent heat of fusion [J/kg]

Sw_res = 0.05;        % Residual liquid water saturation [-]
Sw_max = 1.0;         % Maximum liquid water saturation [-]

alpha = 0.26e-6;      % van Genuchten alpha [1/Pa]
n = 1.85;             % van Genuchten n [-]
m = 0.46;             % van Genuchten m [-]
% Usually m = 1 - 1/n
% For n = 1.85, m = 0.4595, so 0.46 is fine.

%% Hydraulic parameters
k_int = 1.3e-10;      % Intrinsic permeability [m^2]
rho_w = 1000;         % Water density [kg/m^3]
g = 9.81;             % Gravity [m/s^2]
mu = 1.793e-3;        % Dynamic viscosity [Pa.s]

kr_min = 1e-4;        % Minimum relative permeability [-]

%% Temperature range
T = linspace(263.15, 278.15, 1000);   % Temperature [K]
Tc = T - Tf;                           % Temperature [degC]

%% Initialize variables
Sw = ones(size(T));
dSw_dT = zeros(size(T));
kr = ones(size(T));

%% Frozen zone
frozen = T < Tf;

%% Equivalent suction / capillary pressure from Clausius-Clapeyron
% Positive for T < Tf
P = zeros(size(T));
P(frozen) = -rho_w * Lf .* (T(frozen) - Tf) ./ Tf;

%% Water saturation Sw(T)
A = alpha .* P(frozen);

Sw(frozen) = Sw_res + ...
    (Sw_max - Sw_res) .* (1 + A.^n).^(-m);

%% Analytical derivative dSw/dT
dP_dT = -rho_w * Lf / Tf;

% dSw/dT = dSw/dP * dP/dT
% Since dP/dT is negative and dSw/dP is negative, dSw/dT is positive.
dSw_dT(frozen) = ...
    m .* n .* (Sw_max - Sw_res) .* alpha .* ...
    (rho_w * Lf / Tf) .* ...
    A.^(n - 1) .* ...
    (1 + A.^n).^(-m - 1);

%% Effective saturation
Se = (Sw - Sw_res) ./ (Sw_max - Sw_res);

% Avoid numerical problems
Se = max(0, min(1, Se));

%% Relative permeability kr(T)
% Mualem-van Genuchten relative permeability
kr_raw = sqrt(Se) .* ...
    (1 - (1 - Se.^(1/m)).^m).^2;

kr = max(kr_min, kr_raw);

% For unfrozen region, enforce kr = 1
kr(~frozen) = 1.0;

%% Hydraulic conductivity Kw(T)
Kw_sat = k_int * rho_w * g / mu;   % Saturated hydraulic conductivity [m/s]
Kw = kr .* Kw_sat;

%% Display saturated hydraulic conductivity
fprintf('Saturated hydraulic conductivity Kw_sat = %.4e m/s\n', Kw_sat);

%% Plot Sw(T)
figure;
plot(Tc, Sw, 'LineWidth', 2);
xlabel('Temperature, T - T_f [^{\circ}C]');
ylabel('Water saturation, S_w [-]');
title('VG Freezing Water Saturation Curve');
grid on;
xline(0, '--', 'T_f');

%% Plot derivative dSw/dT
figure;
plot(Tc, dSw_dT, 'LineWidth', 2);
xlabel('Temperature, T - T_f [^{\circ}C]');
ylabel('dS_w/dT [1/K]');
title('Derivative of Water Saturation with Respect to Temperature');
grid on;
xline(0, '--', 'T_f');

%% Plot relative permeability kr(T)
figure;
semilogy(Tc, kr, 'LineWidth', 2);
xlabel('Temperature, T - T_f [^{\circ}C]');
ylabel('Relative permeability, k_r [-]');
title('Mualem-VG Relative Permeability Curve');
grid on;
xline(0, '--', 'T_f');

%% Plot hydraulic conductivity Kw(T)
figure;
semilogy(Tc, Kw, 'LineWidth', 2);
xlabel('Temperature, T - T_f [^{\circ}C]');
ylabel('Hydraulic conductivity, K_w [m/s]');
title('Hydraulic Conductivity Curve');
grid on;
xline(0, '--', 'T_f');

%% Combined figure
figure;

subplot(2,2,1)
plot(Tc, Sw, 'LineWidth', 2);
xlabel('T - T_f [^{\circ}C]');
ylabel('S_w [-]');
title('Water Saturation');
grid on;
xline(0, '--');

subplot(2,2,2)
plot(Tc, dSw_dT, 'LineWidth', 2);
xlabel('T - T_f [^{\circ}C]');
ylabel('dS_w/dT [1/K]');
title('Derivative of S_w');
grid on;
xline(0, '--');

subplot(2,2,3)
semilogy(Tc, kr, 'LineWidth', 2);
xlabel('T - T_f [^{\circ}C]');
ylabel('k_r [-]');
title('Relative Permeability');
grid on;
xline(0, '--');

subplot(2,2,4)
semilogy(Tc, Kw, 'LineWidth', 2);
xlabel('T - T_f [^{\circ}C]');
ylabel('K_w [m/s]');
title('Hydraulic Conductivity');
grid on;
xline(0, '--');