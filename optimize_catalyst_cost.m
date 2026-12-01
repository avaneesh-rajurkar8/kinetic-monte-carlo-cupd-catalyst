% OPTIMIZE_CATALYST_COST Techno-Economic Bitstring GA + KMC pipeline.
% Uses Nov 2026 spot molar ratios (Pd/Cu = 3,842x) with a single 10% bulk discount.
clear; clc; close all;

%% 1. Simulation & Reactor Parameters (Identical Fixed Time Window)
params.N_grid    = 64;
params.N_tile    = 8;
params.T         = 443.15;    % 170 C (K)
params.P_furf    = 0.05;      % bar
params.P_FOL     = 0.00;      % bar
params.P_H2      = 1.00;      % bar
params.max_time  = 1.0e-3;    % Fixed 1.0 ms physical aging/sampling window
params.max_steps = 500000;    % Safety ceiling

%% 2. Market-Grounded Techno-Economic Parameters (Nov 2026 Spot, Single 10% Discount)
% Undiscounted spot molar prices: Pd = $3,005.77/mol, Cu = $0.7824/mol => M_Pd = 3842.0
% Discount factor (0.90) is applied ONCE via w_capex (no double-discounting).
econ.vol_discount = 0.90;     % 10% bulk procurement volume discount
econ.R_FOL        = 1.00;     % (+) Normalized gross margin per mol FOL ($0.0254/mol)
econ.C_waste      = 5.37;     % (-) Lost furfural feed per mol THFA ($0.1365/$0.0254)
econ.C_coke_site  = 2500.0;   % (-) Downtime & regeneration penalty * coked_frac
econ.C_Cu         = 1.00;     % (-) Undiscounted spot Cu molar baseline ($0.7824/mol)
econ.M_Pd         = 3842.0;   % (-) True atomic Pd/Cu spot molar ratio
econ.w_capex_spot = 1.15;     % (-) Spot CapEx amortization weight
econ.w_capex      = econ.w_capex_spot * econ.vol_discount; % 1.035 (discounted once)

n_vars   = params.N_tile^2;
pop_size = 60;

% Stratified initial population across 10% to 55% Pd
rng(42, 'twister');
init_pop = zeros(pop_size, n_vars);
p_levels = linspace(0.10, 0.55, pop_size);
for i = 1:pop_size
    init_pop(i, :) = double(rand(1, n_vars) < p_levels(i));
end

if isempty(gcp('nocreate'))
    parpool('Processes');
end

options = optimoptions('ga', ...
    'PopulationType', 'bitstring', ...
    'PopulationSize', pop_size, ...
    'InitialPopulationMatrix', init_pop, ...
    'MaxGenerations', 80, ...
    'MaxStallGenerations', 25, ...
    'EliteCount', 6, ...
    'CrossoverFraction', 0.8, ...
    'CrossoverFcn', 'crossoverscattered', ...
    'MutationFcn', {@mutationuniform, 0.04}, ...
    'UseParallel', true, ...
    'Display', 'iter', ...
    'PlotFcn', {@gaplotbestf});

fitness_fcn = @(chrom) evaluate_economic_candidate(chrom, params, econ);

%% 3. Run Cost-Optimized Bitstring GA
fprintf('Starting Cost-Optimized Bitstring GA (M_Pd = %.1fx Cu, w_capex = %.3f)...\n', ...
    econ.M_Pd, econ.w_capex);
rng(42, 'twister');
[best_chrom_cost, ~] = ga(fitness_fcn, n_vars, [], [], [], [], [], [], [], options);

%% 4. Independent Multi-Seed Verification & Save
best_geo_cost = surface_geometry(best_chrom_cost, params.N_grid, params.N_tile);
N_eval = 10;
tof_v = zeros(N_eval,1); thfa_v = zeros(N_eval,1);
sel_v = zeros(N_eval,1); coke_v = zeros(N_eval,1);
for s = 1:N_eval
    rng(600 + s);
    r = kmc_engine(best_geo_cost, params);
    tof_v(s)  = r.TOF_FOL;
    thfa_v(s) = r.TOF_THFA;
    sel_v(s)  = r.selectivity;
    coke_v(s) = r.coked_frac;
end

final_res_cost.TOF_FOL     = mean(tof_v);
final_res_cost.TOF_THFA    = mean(thfa_v);
final_res_cost.selectivity = mean(sel_v);
final_res_cost.coked_frac  = mean(coke_v);

metal_capex = econ.w_capex * (econ.C_Cu * (1 - best_geo_cost.pd_fraction) + ...
                              econ.M_Pd * best_geo_cost.pd_fraction);
net_profit  = (econ.R_FOL * final_res_cost.TOF_FOL) ...
            - (econ.C_waste * final_res_cost.TOF_THFA) ...
            - (econ.C_coke_site * final_res_cost.coked_frac) ...
            - metal_capex;

save('optimal_catalyst_cost.mat', 'best_chrom_cost', 'best_geo_cost', ...
     'params', 'econ', 'final_res_cost', 'net_profit', 'metal_capex');

cu_coord = best_geo_cost.n_Pd_neighbors(best_geo_cost.is_Cu);
fprintf('\n=== COST-OPTIMIZED CATALYST PERFORMANCE (64x64, t = %.1f ms) ===\n', params.max_time*1e3);
fprintf('Optimal Pd Loading          : %.1f %%\n', best_geo_cost.pd_fraction * 100);
fprintf('4+ Atom Pd Cluster Sites    : %d sites\n', nnz(best_geo_cost.is_Pd_cluster));
fprintf('Mean Pd Neighbors per Cu    : %.2f\n', mean(cu_coord));
fprintf('Mean H* Spillover Efficiency: %.1f %%\n', mean(best_geo_cost.H_spillover_eff(best_geo_cost.is_Cu))*100);
fprintf('FOL Product Selectivity     : %.2f %%\n', final_res_cost.selectivity * 100);
fprintf('FOL Turnover Freq (TOF)     : %.2f s^-1 site^-1\n', final_res_cost.TOF_FOL);
fprintf('Coked Surface Fraction      : %.2f %%\n', final_res_cost.coked_frac * 100);
fprintf('Amortized Metal CapEx       : %.2f units\n', metal_capex);
fprintf('Net Economic Profit Score   : %.2f units\n', net_profit);
fprintf('Saved to optimal_catalyst_cost.mat\n');

%% 5. Visualization Dashboard
figure('Color', [0.05 0.08 0.14], 'Position', [80 80 1250 400]);

subplot(1, 3, 1);
imagesc(best_geo_cost.M);
colormap(gca, [0.85 0.45 0.15; 0.65 0.72 0.78]);
title(sprintf('Cost-Optimal Topology (Pd = %.1f%%)', best_geo_cost.pd_fraction*100), 'Color', 'w');
xlabel('Lattice X', 'Color', 'w'); ylabel('Lattice Y', 'Color', 'w');
set(gca, 'XColor', 'w', 'YColor', 'w'); axis square;
colorbar('Ticks', [0.25, 0.75], 'TickLabels', {'Cu (0)', 'Pd (1)'}, 'Color', 'w');

subplot(1, 3, 2);
imagesc(best_geo_cost.H_spillover_eff);
colormap(gca, parula);
title('Local H^* Spillover Efficiency \eta_{spill}', 'Color', 'w');
xlabel('Lattice X', 'Color', 'w'); ylabel('Lattice Y', 'Color', 'w');
set(gca, 'XColor', 'w', 'YColor', 'w'); axis square;
colorbar('Color', 'w');

subplot(1, 3, 3);
imagesc(best_geo_cost.n_Pd_neighbors .* best_geo_cost.is_Cu);
title('Cu Ligand Coordination (n_{Pd} Neighbors)', 'Color', 'w');
xlabel('Lattice X', 'Color', 'w'); ylabel('Lattice Y', 'Color', 'w');
set(gca, 'XColor', 'w', 'YColor', 'w'); axis square;
colorbar('Color', 'w');

%% --- Paired CRN Techno-Economic Fitness ---
function neg_profit = evaluate_economic_candidate(chrom, params, econ)
    geo = surface_geometry(chrom, params.N_grid, params.N_tile);

    N_seeds = 3;
    tof_fol = 0; tof_thfa = 0; coke_sum = 0;
    for s = 1:N_seeds
        rng(100 + s);  % Paired CRN seeds
        res = kmc_engine(geo, params);
        tof_fol  = tof_fol  + res.TOF_FOL;
        tof_thfa = tof_thfa + res.TOF_THFA;
        coke_sum = coke_sum + res.coked_frac;
    end

    avg_fol  = tof_fol / N_seeds;
    avg_thfa = tof_thfa / N_seeds;
    avg_coke = coke_sum / N_seeds;

    metal_capex = econ.w_capex * (econ.C_Cu * (1 - geo.pd_fraction) + ...
                                  econ.M_Pd * geo.pd_fraction);

    profit = (econ.R_FOL * avg_fol) ...
           - (econ.C_waste * avg_thfa) ...
           - (econ.C_coke_site * avg_coke) ...
           - metal_capex;

    neg_profit = -profit;
end