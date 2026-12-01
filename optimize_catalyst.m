% OPTIMIZE_CATALYST Closed-loop GA + KMC for unconstrained kinetic performance.
% Uses native bitstring GA, stratified initialization (10%-55% Pd), and Common Random Numbers.
clear; clc; close all;

%% 1. Simulation & Reactor Parameters (Fixed Physical Time Window)
params.N_grid    = 64;        % 64x64 periodic lattice (8x8 tiling of 8x8 supercell)
params.N_tile    = 8;         % 64 binary GA variables
params.T         = 443.15;    % 170 C (K)
params.P_furf    = 0.05;      % Inlet furfural partial pressure (bar)
params.P_FOL     = 0.00;      % Inlet FOL partial pressure (bar)
params.P_H2      = 1.00;      % Excess H2 partial pressure (bar)
params.max_time  = 1.0e-3;    % Fixed 1.0 ms physical aging/sampling window
params.max_steps = 500000;    % Safety ceiling (max_time is always active stop)

n_vars   = params.N_tile^2;
pop_size = 60;

% Stratified initial population across 10% to 55% Pd (eliminates 50% init bias)
rng(42, 'twister');
init_pop = zeros(pop_size, n_vars);
p_levels = linspace(0.10, 0.55, pop_size);
for i = 1:pop_size
    init_pop(i, :) = double(rand(1, n_vars) < p_levels(i));
end

if isempty(gcp('nocreate'))
    parpool('Processes');
end

% Native bitstring GA (honors @mutationuniform; rate 0.04 => 2% effective bit flip)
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

fitness_fcn = @(chrom) evaluate_perf_candidate(chrom, params);

%% 2. Run Unconstrained Performance GA
fprintf('Starting Performance-Optimized Bitstring GA (t_sim = %.1f ms)...\n', params.max_time*1e3);
rng(42, 'twister');
[best_chrom, ~] = ga(fitness_fcn, n_vars, [], [], [], [], [], [], [], options);

%% 3. Independent Multi-Seed Verification & Save
best_geo = surface_geometry(best_chrom, params.N_grid, params.N_tile);
N_eval = 10;
tof_v = zeros(N_eval,1); sel_v = zeros(N_eval,1); coke_v = zeros(N_eval,1);
for s = 1:N_eval
    rng(500 + s);
    r = kmc_engine(best_geo, params);
    tof_v(s)  = r.TOF_FOL;
    sel_v(s)  = r.selectivity;
    coke_v(s) = r.coked_frac;
end

final_res.TOF_FOL     = mean(tof_v);
final_res.selectivity = mean(sel_v);
final_res.coked_frac  = mean(coke_v);

save('optimal_catalyst.mat', 'best_chrom', 'best_geo', 'params', 'final_res');

cu_coord = best_geo.n_Pd_neighbors(best_geo.is_Cu);
fprintf('\n=== PERFORMANCE-OPTIMIZED CATALYST (64x64, t = %.1f ms) ===\n', params.max_time*1e3);
fprintf('Optimal Pd Loading          : %.1f %%\n', best_geo.pd_fraction * 100);
fprintf('4+ Atom Pd Cluster Sites    : %d sites\n', nnz(best_geo.is_Pd_cluster));
fprintf('Mean Pd Neighbors per Cu    : %.2f\n', mean(cu_coord));
fprintf('Mean H* Spillover Efficiency: %.1f %%\n', mean(best_geo.H_spillover_eff(best_geo.is_Cu))*100);
fprintf('FOL Product Selectivity     : %.2f %%\n', final_res.selectivity * 100);
fprintf('FOL Turnover Freq (TOF)     : %.2f s^-1 site^-1\n', final_res.TOF_FOL);
fprintf('Coked Surface Fraction      : %.2f %%\n', final_res.coked_frac * 100);
fprintf('Saved to optimal_catalyst.mat\n');

%% 4. Visualization Dashboard
figure('Color', [0.05 0.08 0.14], 'Position', [80 80 1250 400]);

subplot(1, 3, 1);
imagesc(best_geo.M);
colormap(gca, [0.85 0.45 0.15; 0.65 0.72 0.78]);
title(sprintf('Perf-Optimal Topology (Pd = %.1f%%)', best_geo.pd_fraction*100), 'Color', 'w');
xlabel('Lattice X', 'Color', 'w'); ylabel('Lattice Y', 'Color', 'w');
set(gca, 'XColor', 'w', 'YColor', 'w'); axis square;
colorbar('Ticks', [0.25, 0.75], 'TickLabels', {'Cu (0)', 'Pd (1)'}, 'Color', 'w');

subplot(1, 3, 2);
imagesc(best_geo.H_spillover_eff);
colormap(gca, parula);
title('Local H^* Spillover Efficiency \eta_{spill}', 'Color', 'w');
xlabel('Lattice X', 'Color', 'w'); ylabel('Lattice Y', 'Color', 'w');
set(gca, 'XColor', 'w', 'YColor', 'w'); axis square;
colorbar('Color', 'w');

subplot(1, 3, 3);
imagesc(best_geo.n_Pd_neighbors .* best_geo.is_Cu);
title('Cu Ligand Coordination (n_{Pd} Neighbors)', 'Color', 'w');
xlabel('Lattice X', 'Color', 'w'); ylabel('Lattice Y', 'Color', 'w');
set(gca, 'XColor', 'w', 'YColor', 'w'); axis square;
colorbar('Color', 'w');

%% --- Paired Common-Random-Number (CRN) Kinetic Fitness ---
function neg_fitness = evaluate_perf_candidate(chrom, params)
    geo = surface_geometry(chrom, params.N_grid, params.N_tile);

    N_seeds = 3;
    tof_sum = 0; sel_sum = 0; coke_sum = 0;
    for s = 1:N_seeds
        rng(100 + s);  % Paired CRN seeds prevent noise cherry-picking
        res = kmc_engine(geo, params);
        tof_sum  = tof_sum  + res.TOF_FOL;
        sel_sum  = sel_sum  + res.selectivity;
        coke_sum = coke_sum + res.coked_frac;
    end

    avg_TOF  = tof_sum / N_seeds;
    avg_sel  = sel_sum / N_seeds;
    avg_coke = coke_sum / N_seeds;

    % Unconstrained kinetic objective (zero metal CapEx penalty)
    coke_penalty = 500.0 * avg_coke;
    fitness = (avg_TOF * (avg_sel^4)) - coke_penalty;
    neg_fitness = -fitness;
end