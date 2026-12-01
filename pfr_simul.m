% PFR_SIMUL Multiscale 1D Isothermal Packed-Bed Reactor coupled to KMC.
% Uses a 2nd-order Midpoint (RK2) integrator with exact carbon conservation
% and a fixed 1.0 ms physical aging window per axial zone.
clear; clc; close all;

%% 1. Load Cost-Optimized Catalyst & Construct Composition-Matched Random Control
if ~isfile('optimal_catalyst_cost.mat')
    error('optimal_catalyst_cost.mat not found. Run optimize_catalyst_cost.m first.');
end
data = load('optimal_catalyst_cost.mat');
params_base = data.params;
N_grid = params_base.N_grid;
N_tile = params_base.N_tile;

% Rebuild geo struct so dynamic spillover fields are populated without re-running GA
geo_opt = surface_geometry(data.best_geo_cost.M, N_grid, N_tile);
fprintf('Loaded Cost-Optimized Catalyst (Pd = %.1f%%)\n', geo_opt.pd_fraction * 100);

% Composition-matched disordered alloy (exact same Pd atom count on 64x64 grid)
rng(777, 'twister');
n_pd_total = round(geo_opt.pd_fraction * N_grid^2);
M_rand = zeros(N_grid, N_grid);
M_rand(randperm(N_grid^2, n_pd_total)) = 1;
geo_rand = surface_geometry(M_rand, N_grid, N_tile);

%% 2. Reactor Sizing & Inlet Conditions
L_bed        = 1.0;        % Reactor length (m)
N_zones      = 20;         % Axial discretization slices
dz           = L_bed / N_zones;
z_grid       = linspace(0, L_bed, N_zones + 1);

F_furf_0     = 1.00;       % Inlet furfural molar flow (mol/s)
F_FOL_0      = 0.00;       % Inlet FOL molar flow (mol/s)
F_H2_0       = 20.00;      % Excess H2 molar flow (mol/s)
P_tot        = 1.05;       % Total operating pressure (bar)

N_sites_bed  = 4.5e-3;     % Active surface sites in bed (mol sites)
dN_sites     = N_sites_bed / N_zones;

params_base.max_time  = 1.0e-3;
params_base.max_steps = 500000;

%% 3. Axial Integration via 2nd-Order Midpoint (RK2)
fprintf('Integrating 1D Packed-Bed Reactor via RK2 Midpoint across %d zones (t_sim = %.1f ms)...\n', ...
    N_zones, params_base.max_time * 1e3);

[prof_opt,  warn_opt]  = integrate_pfr_rk2(geo_opt,  params_base, N_zones, dN_sites, F_furf_0, F_FOL_0, F_H2_0, P_tot);
[prof_rand, warn_rand] = integrate_pfr_rk2(geo_rand, params_base, N_zones, dN_sites, F_furf_0, F_FOL_0, F_H2_0, P_tot);

if warn_opt || warn_rand
    warning('One or more zones hit max_steps before max_time. Increase params_base.max_steps.');
end

%% 4. Outlet Performance Summary
X_opt    = (1 - prof_opt.F_furf(end)  / F_furf_0) * 100;
X_rand   = (1 - prof_rand.F_furf(end) / F_furf_0) * 100;
Y_opt    = (prof_opt.F_FOL(end)  / F_furf_0) * 100;
Y_rand   = (prof_rand.F_FOL(end) / F_furf_0) * 100;
S_opt    = (Y_opt  / max(X_opt,  1e-9)) * 100;
S_rand   = (Y_rand / max(X_rand, 1e-9)) * 100;
coke_opt  = mean(prof_opt.coked_frac)  * 100;
coke_rand = mean(prof_rand.coked_frac) * 100;

cb_err_opt  = abs((prof_opt.F_furf(end)  + prof_opt.F_FOL(end)  + prof_opt.F_THFA(end))  - F_furf_0);
cb_err_rand = abs((prof_rand.F_furf(end) + prof_rand.F_FOL(end) + prof_rand.F_THFA(end)) - F_furf_0);

fprintf('\n================ PACKED-BED REACTOR OUTLET (z = %.1f m, RK2) ================\n', L_bed);
fprintf('Metric                     | GA-Optimized Catalyst | Disordered Alloy\n');
fprintf('------------------------------------------------------------------------\n');
fprintf('Pd Loading                 |              %6.1f %% |         %6.1f %%\n', geo_opt.pd_fraction*100, geo_rand.pd_fraction*100);
fprintf('Furfural Conversion (X)    |              %6.2f %% |         %6.2f %%\n', X_opt, X_rand);
fprintf('FOL Selectivity (S_FOL)    |              %6.2f %% |         %6.2f %%\n', S_opt, S_rand);
fprintf('FOL Single-Pass Yield (Y)  |              %6.2f %% |         %6.2f %%\n', Y_opt, Y_rand);
fprintf('Bed-Averaged Coked Sites   |              %6.2f %% |         %6.2f %%\n', coke_opt, coke_rand);
fprintf('Carbon Balance Residual    |             %.2e |        %.2e\n', cb_err_opt, cb_err_rand);
fprintf('========================================================================\n');

save('pfr_results.mat', 'z_grid', 'prof_opt', 'prof_rand', 'geo_opt', 'geo_rand');

%% 5. Axial Profiles Dashboard
figure('Color', [0.05 0.08 0.14], 'Position', [80 80 1250 420]);

subplot(1, 3, 1);
plot(z_grid, (1 - prof_opt.F_furf/F_furf_0)*100, '-o', 'Color', [0.18 0.80 0.44], 'LineWidth', 2); hold on;
plot(z_grid, (1 - prof_rand.F_furf/F_furf_0)*100, '--s', 'Color', [0.85 0.30 0.25], 'LineWidth', 2);
title('Furfural Conversion Along Bed (RK2)', 'Color', 'w');
xlabel('Axial Position z (m)', 'Color', 'w'); ylabel('Conversion X (%)', 'Color', 'w');
legend('GA-Optimized', 'Disordered Alloy', 'Location', 'southeast', 'TextColor', 'w', 'Color', [0.1 0.14 0.22]);
grid on; set(gca, 'Color', [0.08 0.11 0.18], 'XColor', 'w', 'YColor', 'w');

subplot(1, 3, 2);
plot(z_grid, (prof_opt.F_FOL/F_furf_0)*100, '-o', 'Color', [0.18 0.80 0.44], 'LineWidth', 2); hold on;
plot(z_grid, (prof_rand.F_FOL/F_furf_0)*100, '--s', 'Color', [0.85 0.30 0.25], 'LineWidth', 2);
plot(z_grid, (prof_rand.F_THFA/F_furf_0)*100, ':d', 'Color', [0.95 0.70 0.20], 'LineWidth', 2);
title('Product Yields (FOL vs. THFA)', 'Color', 'w');
xlabel('Axial Position z (m)', 'Color', 'w'); ylabel('Molar Yield (%)', 'Color', 'w');
legend('FOL (GA-Opt)', 'FOL (Random)', 'THFA (Random)', 'Location', 'east', 'TextColor', 'w', 'Color', [0.1 0.14 0.22]);
grid on; set(gca, 'Color', [0.08 0.11 0.18], 'XColor', 'w', 'YColor', 'w');

subplot(1, 3, 3);
z_mid = z_grid(1:end-1) + dz/2;
plot(z_mid, prof_opt.coked_frac*100, '-o', 'Color', [0.18 0.80 0.44], 'LineWidth', 2); hold on;
plot(z_mid, prof_rand.coked_frac*100, '--s', 'Color', [0.85 0.30 0.25], 'LineWidth', 2);
title('Axial Site Coking Profile (t = 1.0 ms)', 'Color', 'w');
xlabel('Axial Position z (m)', 'Color', 'w'); ylabel('Coked Surface Fraction (%)', 'Color', 'w');
legend('GA-Optimized', 'Disordered Alloy', 'Location', 'best', 'TextColor', 'w', 'Color', [0.1 0.14 0.22]);
grid on; set(gca, 'Color', [0.08 0.11 0.18], 'XColor', 'w', 'YColor', 'w');

%% --- Carbon-Conserving 2nd-Order Midpoint (RK2) Integrator ---
function [prof, hit_cap] = integrate_pfr_rk2(geo, params_base, N_zones, dN_sites, F_furf_0, F_FOL_0, F_H2_0, P_tot)
    prof.F_furf     = zeros(N_zones + 1, 1);
    prof.F_FOL      = zeros(N_zones + 1, 1);
    prof.F_THFA     = zeros(N_zones + 1, 1);
    prof.coked_frac = zeros(N_zones, 1);

    prof.F_furf(1) = F_furf_0;
    prof.F_FOL(1)  = F_FOL_0;
    prof.F_THFA(1) = 0.0;
    F_H2 = F_H2_0;

    hit_cap = false;

    for z = 1:N_zones
        F_furf = prof.F_furf(z);
        F_FOL  = prof.F_FOL(z);
        F_THFA = prof.F_THFA(z);

        % Stage 1: Evaluate KMC at slice inlet to predict midpoint flows
        p1 = make_pressures(params_base, F_furf, F_FOL, F_THFA, F_H2, P_tot);
        rng(2000 + z);
        res1 = kmc_engine(geo, p1);
        hit_cap = hit_cap || res1.hit_max_steps;

        [F_furf_m, F_FOL_m, F_THFA_m, F_H2_m] = advance_flows( ...
            F_furf, F_FOL, F_THFA, F_H2, res1, 0.5 * dN_sites);

        % Stage 2: Evaluate KMC at slice midpoint and advance full zone
        p2 = make_pressures(params_base, F_furf_m, F_FOL_m, F_THFA_m, F_H2_m, P_tot);
        rng(3000 + z);
        res2 = kmc_engine(geo, p2);
        hit_cap = hit_cap || res2.hit_max_steps;

        [prof.F_furf(z+1), prof.F_FOL(z+1), prof.F_THFA(z+1), F_H2] = advance_flows( ...
            F_furf, F_FOL, F_THFA, F_H2, res2, dN_sites);
        prof.coked_frac(z) = res2.coked_frac;
    end
end

function p_loc = make_pressures(params_base, F_furf, F_FOL, F_THFA, F_H2, P_tot)
    F_tot = F_furf + F_FOL + F_THFA + F_H2;
    p_loc = params_base;
    p_loc.P_furf = P_tot * (F_furf / F_tot);
    p_loc.P_FOL  = P_tot * (F_FOL  / F_tot);
    p_loc.P_H2   = P_tot * (F_H2   / F_tot);
end

function [F_furf_n, F_FOL_n, F_THFA_n, F_H2_n] = advance_flows(F_furf, F_FOL, F_THFA, F_H2, res, dN)
    r_furf_to_FOL  = res.TOF_FOL       * dN;
    r_furf_to_THFA = res.TOF_THFA_furf * dN;
    r_FOL_to_THFA  = res.TOF_THFA_FOL  * dN;

    tot_furf_cons = r_furf_to_FOL + r_furf_to_THFA;
    if tot_furf_cons > F_furf && tot_furf_cons > 0
        scale = F_furf / tot_furf_cons;
        r_furf_to_FOL  = r_furf_to_FOL  * scale;
        r_furf_to_THFA = r_furf_to_THFA * scale;
    end
    if r_FOL_to_THFA > (F_FOL + r_furf_to_FOL)
        r_FOL_to_THFA = max(0.0, F_FOL + r_furf_to_FOL);
    end

    F_furf_n = F_furf - r_furf_to_FOL - r_furf_to_THFA;
    F_FOL_n  = F_FOL  + r_furf_to_FOL - r_FOL_to_THFA;
    F_THFA_n = F_THFA + r_furf_to_THFA + r_FOL_to_THFA;
    F_H2_n   = max(0.1, F_H2 - r_furf_to_FOL - 3*r_furf_to_THFA - 2*r_FOL_to_THFA);
end