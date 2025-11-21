clc; clear; close all;

%% CONSTANT
c = 3e8;
eps0 = 8.854e-12;
mu0 = 4e-7*pi;

%% PARAMETERS
f = 4e9;
w = 2*pi*f;

eps_r1 = 1;
mu_r1 = 1;
eps_r2 = 1;
mu_r2 = 4;
eps_r3 = 1.75;
mu_r3 = 1;
eps1 = eps_r1*eps0;
mu1 = mu_r1*mu0;
eps2 = eps_r2*eps0;
mu2 = mu_r2*mu0;
eps3 = eps_r3*eps0;
mu3 = mu_r3*mu0;

h = 1e-2;

n1 = sqrt(eps1*mu1);
n2 = sqrt(eps2*mu2);
n3 = sqrt(eps3*mu3);

% characteristic impedance
zeta1 = sqrt(mu1/eps1);
zeta2 = sqrt(mu2/eps2);
zeta3 = sqrt(mu3/eps3);

%% Forward problem
k1 = w/c;
c2 = c/sqrt(eps_r2*mu_r2);
k2 = w/c2;
c3 = c/sqrt(eps_r3*mu_r3);
k3 = w/c3;

theta_i = 0:0.5:90;

k1z = k1*cosd(theta_i);
k1t = k1*sind(theta_i);
k2z = sqrt(k2^2 - k1t.^2);
k2t = k1t;
k3t = k1t;
k3z = sqrt(k3^2 - k3t.^2);

E = zeros(4, length(theta_i));  

for n = 1:length(theta_i)
    A = [  -1,              1,             1,              0;
           0,    exp(1j*k2z(n)*h),  exp(-1j*k2z(n)*h),  -exp(-1j*k3z(n)*h);
           k1z(n),  -k2z(n)/mu_r2,   k2z(n)/mu_r2,        0;
           0,  -(k2z(n)/mu_r2)*exp(1j*k2z(n)*h),  (k2z(n)/mu_r2)*exp(-1j*k2z(n)*h),  -(k3z(n)/mu_r3)*exp(-1j*k3z(n)*h)];
    b = [1; 0; k1z(n); 0];
    E(:, n) = A\b;
end
    
figure
hold on; grid on
plot(theta_i, abs(E), "LineWidth", 2)
legend(["E^r=\Gamma_{12}", "E^+=\Gamma_{23}", "E^-=T_{12}", "E^t=T_{23}"], "Location", "southwest")
xlabel("\theta_i [degree]"); ylabel("|E| [V/m]");
title("Solution of the boundary conditions")

% conservation of energy --> Poynting vector
E_i = 1;
E_r = E(1, :);
E_t = E(4, :);
E_plus = E(2, :);
E_minus = E(3, :);

theta_t = asind(n1/n3*sind(theta_i));

P_i_abs = abs(E_i).^2/(2*zeta1).*cosd(theta_i);

P_r_abs = abs(E_r).^2/(2*zeta1).*cosd(theta_i);
P_t_abs = abs(E_t).^2/(2*zeta3).*cosd(theta_t);

figure
hold on; grid on
plot(theta_i, P_i_abs, "-k", "LineWidth", 2)
plot(theta_i, P_t_abs + P_r_abs, "--","Color", [0.2 0.6 1], "LineWidth", 2)
xlabel("\theta_i [degree]"); ylabel("Power P over a uniary surface on the z-axis [W]");
title("Conservation of energy")
legend("P^i", "P^r+P^t")

figure
hold on; grid on
plot(theta_i, P_i_abs, "--r", "LineWidth", 2)
plot(theta_i, P_r_abs, "-.m", "LineWidth", 2)
plot(theta_i, P_t_abs, "-k", "LineWidth", 2)
xlabel("\theta_i [degree]"); ylabel("Power P over a uniary surface on the z-axis [W]");
title("Power of the fields")
legend("P^i", "P^r", "P^t")

% return
%% Inverse problem

% pick two angles
theta_i1 = 20;
theta_i2 = 30;
ind_theta_1 = find(theta_i == theta_i1);
ind_theta_2 = find(theta_i == theta_i2);

% True reflection coefficients
Gamma_1_measured = E(1, ind_theta_1);
Gamma_2_measured = E(1, ind_theta_2);
 
fprintf("=== TRUE VALUES ===\n");
fprintf("μ_r2 = %.4f\n", mu_r2);
fprintf("h = %.2f cm\n", h*100);
fprintf("|Γ₁(θ=%d°)| = %.6f\n", theta_i1, abs(Gamma_1_measured));
fprintf("|Γ₂(θ=%d°)| = %.6f\n\n", theta_i2, abs(Gamma_2_measured));

mu_r2_range = linspace(2, 6, 1001);     
h_range = linspace(0.005, 0.015, 1001); 

error_map = zeros(length(h_range), length(mu_r2_range));

for i = 1:length(mu_r2_range)
    for j = 1:length(h_range)
        mu_r2_test = mu_r2_range(i);
        h_test = h_range(j);
        Gamma_1_calc = forward_problem(theta_i1, mu_r2_test, h_test);
        Gamma_2_calc = forward_problem(theta_i2, mu_r2_test, h_test);
        f1 = abs(Gamma_1_calc) - abs(Gamma_1_measured);
        f2 = abs(Gamma_2_calc) - abs(Gamma_2_measured);
        error_map(j, i) = 1 / (f1^2 + f2^2);
    end
end

% STEP 4: Find Minimum Error (Best Estimate)
[max_val, max_idx] = max(error_map(:));  % Maximum of 1/error = minimum error
[ind_h, ind_mu] = ind2sub(size(error_map), max_idx);

mu_r2_estimated = mu_r2_range(ind_mu);
h_estimated = h_range(ind_h);

fprintf("=== ESTIMATED VALUES ===\n");
fprintf("μ_r2 = %.4f (error: %.2f%%)\n", mu_r2_estimated, 100*abs(mu_r2_estimated-mu_r2)/mu_r2);
fprintf("h = %.4f cm (error: %.2f%%)\n\n",  h_estimated*100, 100*abs(h_estimated-h)/h);

[X, Y] = meshgrid(mu_r2_range, h_range*100);  % Convert h to cm for plotting
figure
hold on; grid on;
contourf(X, Y, error_map, 50, "LineStyle", "none");
plot(mu_r2, h*100, "r*", "MarkerSize", 15, "LineWidth", 2);
plot(mu_r2_estimated, h_estimated*100, "ko", "MarkerSize", 12, "LineWidth", 2);
colorbar;
xlabel("\mu_{r2}"); ylabel("h [cm]");
title(sprintf("\\theta_{i1}=%d° and \\theta_{i2}=%d°", theta_i1, theta_i2));
legend("", "True Value", "Estimated", "Location", "best");
col_bar = colorbar;
col_bar.Label.String = "1/((f_1-|\Gamma_1|)^2+(f_2-|\Gamma_2|)^2)";

figure
hold on; grid on;
contourf(X, Y, error_map, 50, "LineStyle", "none");
plot(mu_r2, h*100, "r*", "LineWidth", 2);
plot(mu_r2_estimated, h_estimated*100, "ko", "LineWidth", 2);
colorbar;
xlabel("\mu_{r2}"); ylabel("h [cm]");
title(sprintf("Enlargement for \\theta_{i1}=%d° and \\theta_{i2}=%d°", theta_i1, theta_i2));
legend("", "True Value", "Estimated", "Location", "best");
xlim([3.99 4.01]); ylim([0.99 1.01])
col_bar = colorbar;
col_bar.Label.String = "1/((f_1-|\Gamma_1|)^2+(f_2-|\Gamma_2|)^2)";

function Gamma = forward_problem(theta_i, mu_r2, h)
    c = 3e8;
    f = 4e9;
    w = 2*pi*f;
    k1 = w/c;
    c2 = c/sqrt(mu_r2);
    k2 = w/c2;
    c3 = c/sqrt(1.75);
    k3 = w/c3;
    k1z = k1*cosd(theta_i);
    k1t = k1*sind(theta_i);
    k2z = sqrt(k2^2 - k1t^2);
    k3z = sqrt(k3^2 - k1t^2);
    A = [-1,              1,             1,              0;
         0,    exp(1j*k2z*h),  exp(-1j*k2z*h),  -exp(-1j*k3z*h);
         k1z,  -k2z/mu_r2,   k2z/mu_r2,        0;
         0,  -(k2z/mu_r2)*exp(1j*k2z*h),  (k2z/mu_r2)*exp(-1j*k2z*h),  -(k3z/1)*exp(-1j*k3z*h)];   
    b = [1; 0; k1z; 0];
    E = A \ b;
    Gamma = E(1);  
end
