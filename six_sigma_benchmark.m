% SIX_SIGMA_BENCHMARK Statistical capability audit (N = 400, Kawasaki Pd-Cu defects).
% Uses ISO 22514 percentile Ppk for bounded/skewed CTQs (Selectivity, Coking),
% standard normal Ppk for Net Profit (LSL = 0 break-even), and exact one-sided
% 95% Clopper-Pearson upper confidence bounds on DPMO across all metrics.
clear; clc; close all;

%% 1. Load Converged Catalysts & Economics
if ~isfile('optimal_catalyst_cost.mat') || ~isfile('optimal_catalyst.mat')
    error('Run optimize_catalyst.m and optimize_catalyst_cost.m before six_sigma_benchmark.m.');
end
d_cost = load('optimal_catalyst_cost.mat');
d_perf = load('optimal_catalyst.mat');

econ        = d_cost.econ;
params_base = d_cost.params;
N_grid      = params_base.N_grid;
N_tile      = params_base.N_tile;

% Rebuild geo structs with dynamic spillover fields without re-running GAs
geo_cost = surface_geometry(d_cost.best_geo_cost.M, N_grid, N_tile);
geo_perf = surface_geometry(d_perf.best_geo.M,      N_grid, N_tile);

% Composition-matched Random Alloy (exact same Pd atom count as Cost-Opt GA)
rng(999, 'twister');
n_pd_match = round(geo_cost.pd_fraction * N_grid^2);
M_rand = zeros(N_grid, N_grid);
M_rand(randperm(N_grid^2, n_pd_match)) = 1;
geo_rand = surface_geometry(M_rand, N_grid, N_tile);

candidates = { ...
    struct('name', sprintf('Cost-Opt GA (%.1f%% Pd)', geo_cost.pd_fraction*100), 'geo', geo_cost), ...
    struct('name', sprintf('Perf-Opt GA (%.1f%% Pd)', geo_perf.pd_fraction*100), 'geo', geo_perf), ...
    struct('name', sprintf('Random Alloy (%.1f%% Pd)', geo_rand.pd_fraction*100), 'geo', geo_rand) ...
};

%% 2. Monte Carlo & CTQ Specification Limits
N_mc        = 400;        % Independent perturbed runs per catalyst (CRN paired)
defect_frac = 0.02;       % 2.0% of lattice sites swapped via Kawasaki Pd-Cu exchange
sigma_T     = 2.5;        % Reactor temperature std (K)
sigma_P_rel = 0.05;       % Reactor pressure relative std (5%)

LSL_sel     = 95.0;       % FOL product selectivity LSL (%)
USL_coke    = 1.0;        % Coked surface fraction USL (%)
LSL_profit  = 0.0;        % Commercial break-even hurdle (Net Profit >= 0)

if isempty(gcp('nocreate'))
    parpool('Processes');
end

%% 3. Zero-Jitter KMC Noise Control (Quantifies Intrinsic Gillespie Variance)
N_ctrl = 40;
ctrl_profit = zeros(N_ctrl, 1);
capex_cost  = econ.w_capex * (econ.C_Cu * (1 - geo_cost.pd_fraction) + econ.M_Pd * geo_cost.pd_fraction);
parfor k = 1:N_ctrl
    rng(50000 + k);
    r = kmc_engine(geo_cost, params_base);
    ctrl_profit(k) = (econ.R_FOL * r.TOF_FOL) - (econ.C_waste * r.TOF_THFA) ...
                   - (econ.C_coke_site * r.coked_frac) - capex_cost;
end
sigma_kmc_only = std(ctrl_profit);

%% 4. Paired CRN Monte Carlo Stress Test
fprintf('Running Six Sigma Benchmark (N = %d, Kawasaki Defect = %.1f%%, dT = +/-%.1f K, dP = +/-%.0f%%)...\n', ...
    N_mc, defect_frac*100, sigma_T, sigma_P_rel*100);

results = cell(1, numel(candidates));

for c = 1:numel(candidates)
    base_M = candidates{c}.geo.M;

    tof_arr    = zeros(N_mc, 1);
    sel_arr    = zeros(N_mc, 1);
    coke_arr   = zeros(N_mc, 1);
    profit_arr = zeros(N_mc, 1);
    is_rand_cand = (c == 3);

    parfor k = 1:N_mc
        rng(10000 + k, 'twister');

        dT = sigma_T * randn();
        dP_mult = max(0.5, 1.0 + sigma_P_rel * randn());

        p_run = params_base;
        p_run.T      = params_base.T + dT;
        p_run.P_furf = params_base.P_furf * dP_mult;
        p_run.P_H2   = params_base.P_H2   * dP_mult;

        if is_rand_cand
            M_tmp = zeros(N_grid, N_grid);
            M_tmp(randperm(N_grid^2, n_pd_match)) = 1;
            geo_run = surface_geometry(M_tmp, N_grid, N_tile);
        else
            geo_run = inject_kawasaki_defects(base_M, defect_frac, N_grid, N_tile);
        end
        res = kmc_engine(geo_run, p_run);

        capex = econ.w_capex * (econ.C_Cu * (1 - geo_run.pd_fraction) + ...
                                econ.M_Pd * geo_run.pd_fraction);
        prof  = (econ.R_FOL * res.TOF_FOL) ...
              - (econ.C_waste * res.TOF_THFA) ...
              - (econ.C_coke_site * res.coked_frac) ...
              - capex;

        tof_arr(k)    = res.TOF_FOL;
        sel_arr(k)    = res.selectivity * 100;
        coke_arr(k)   = res.coked_frac  * 100;
        profit_arr(k) = prof;
    end

    results{c}.name   = candidates{c}.name;
    results{c}.tof    = tof_arr;
    results{c}.sel    = sel_arr;
    results{c}.coke   = coke_arr;
    results{c}.profit = profit_arr;
end

save('six_sigma_results.mat', 'results', 'econ', 'LSL_sel', 'USL_coke', 'LSL_profit', 'sigma_kmc_only');

%% 5. Print Capability Report (Non-Normal Percentile Ppk + 95% Clopper-Pearson UCL DPMO)
fprintf('\n=========== SIX SIGMA CAPABILITY REPORT (N = %d, Kawasaki Defect = %.1f%%) ===========\n', ...
    N_mc, defect_frac*100);
fprintf('Intrinsic KMC-only Profit Std (zero jitter, Cost-Opt): +/- %.2f units\n', sigma_kmc_only);
fprintf('Methods: [Pct] = ISO 22514 percentile Ppk for bounded CTQs; [Norm] = Gaussian Ppk.\n');
fprintf('         95%% UCL DPMO = exact one-sided Clopper-Pearson upper confidence bound.\n');

for c = 1:numel(candidates)
    r = results{c};
    fprintf('\n>>> %s   (Mean TOF = %.1f +/- %.1f s^-1)\n', r.name, mean(r.tof), std(r.tof));
    fprintf('CTQ Metric               | Mean +/- Std       |   Ppk (Type)  | Empirical Pass  | 95%% UCL DPMO\n');
    fprintf('-----------------------------------------------------------------------------------------------\n');
    print_ctq('Selectivity (LSL>=95%)',  r.sel,    LSL_sel,    'LSL', 'Pct',  '%');
    print_ctq('Coking      (USL<=1.0%)', r.coke,   USL_coke,   'USL', 'Pct',  '%');
    print_ctq('Net Profit  (LSL>=0)',    r.profit, LSL_profit, 'LSL', 'Norm', ' ');
end

%% 6. Capability Histograms Dashboard
figure('Color', [0.05 0.08 0.14], 'Position', [60 80 1350 430]);
colors = {[0.18 0.78 0.45], [0.15 0.55 0.85], [0.82 0.28 0.25]};

subplot(1, 3, 1); hold on;
for c = 1:3
    histogram(results{c}.profit, 25, 'FaceColor', colors{c}, 'FaceAlpha', 0.65, 'EdgeColor', 'none');
end
xline(LSL_profit, '--r', 'LineWidth', 2);
title('CTQ 1: Net Economic Profit', 'Color', 'w');
xlabel('Net Economic Profit (units)', 'Color', 'w'); ylabel('Frequency', 'Color', 'w');
legend(results{1}.name, results{2}.name, results{3}.name, sprintf('Break-Even (LSL = %.0f)', LSL_profit), ...
    'Location', 'northwest', 'TextColor', 'w', 'Color', [0.1 0.14 0.22]);
grid on; set(gca, 'Color', [0.08 0.11 0.18], 'XColor', 'w', 'YColor', 'w');

subplot(1, 3, 2); hold on;
for c = 1:3
    histogram(results{c}.sel, 25, 'FaceColor', colors{c}, 'FaceAlpha', 0.65, 'EdgeColor', 'none');
end
xline(LSL_sel, '--r', 'LineWidth', 2);
title('CTQ 2: FOL Product Selectivity', 'Color', 'w');
xlabel('FOL Selectivity (%)', 'Color', 'w'); ylabel('Frequency', 'Color', 'w');
legend(results{1}.name, results{2}.name, results{3}.name, sprintf('LSL = %.0f%%', LSL_sel), ...
    'Location', 'northwest', 'TextColor', 'w', 'Color', [0.1 0.14 0.22]);
grid on; set(gca, 'Color', [0.08 0.11 0.18], 'XColor', 'w', 'YColor', 'w');

subplot(1, 3, 3); hold on;
for c = 1:3
    histogram(results{c}.coke, 25, 'FaceColor', colors{c}, 'FaceAlpha', 0.65, 'EdgeColor', 'none');
end
xline(USL_coke, '--r', 'LineWidth', 2);
title('CTQ 3: Catalyst Coking (t = 1.0 ms)', 'Color', 'w');
xlabel('Coked Surface Fraction (%)', 'Color', 'w'); ylabel('Frequency', 'Color', 'w');
legend(results{1}.name, results{2}.name, results{3}.name, sprintf('USL = %.1f%%', USL_coke), ...
    'Location', 'northeast', 'TextColor', 'w', 'Color', [0.1 0.14 0.22]);
grid on; set(gca, 'Color', [0.08 0.11 0.18], 'XColor', 'w', 'YColor', 'w');

%% --- Helper Functions ---
function geo_def = inject_kawasaki_defects(base_M, defect_frac, N_grid, N_tile)
    M_def  = base_M;
    pd_idx = find(M_def == 1);
    cu_idx = find(M_def == 0);
    n_swaps = min([round(0.5 * defect_frac * numel(M_def)), numel(pd_idx), numel(cu_idx)]);
    if n_swaps > 0
        swap_pd = pd_idx(randperm(numel(pd_idx), n_swaps));
        swap_cu = cu_idx(randperm(numel(cu_idx), n_swaps));
        M_def(swap_pd) = 0;
        M_def(swap_cu) = 1;
    end
    geo_def = surface_geometry(M_def, N_grid, N_tile);
end

function val = calc_prctile(x, p)
    xs = sort(x(:));
    n  = numel(xs);
    q  = ((1:n)' - 0.5) / n * 100;
    if p <= q(1)
        val = xs(1);
    elseif p >= q(end)
        val = xs(end);
    else
        val = interp1(q, xs, p, 'linear');
    end
end

function print_ctq(label, x, spec, side, method, unit_str)
    mu = mean(x);
    sd = std(x);
    n  = numel(x);

    if strcmp(side, 'LSL')
        n_pass = sum(x >= spec);
    else
        n_pass = sum(x <= spec);
    end
    n_fail = n - n_pass;

    if strcmp(method, 'Pct')
        med = calc_prctile(x, 50.0);
        if strcmp(side, 'LSL')
            margin = med - spec;
            spread = med - calc_prctile(x, 0.135);
        else
            margin = spec - med;
            spread = calc_prctile(x, 99.865) - med;
        end
    else
        if strcmp(side, 'LSL')
            margin = mu - spec;
        else
            margin = spec - mu;
        end
        spread = 3 * sd;
    end

    if spread > 1e-12
        Ppk = margin / spread;
    elseif margin > 0
        Ppk = Inf;
    elseif margin < 0
        Ppk = -Inf;
    else
        Ppk = 0.0;
    end

    % Exact one-sided 95% Clopper-Pearson upper confidence limit on defect rate
    if n_fail >= n
        ucl_dpmo = 1e6;
    else
        ucl_dpmo = betaincinv(0.95, n_fail + 1, n - n_fail) * 1e6;
    end

    fprintf('%-24s | %6.2f +/- %6.2f %s | %6.2f (%-4s) | %3d/%3d (%5.1f%%) | %12.1f\n', ...
        label, mu, sd, unit_str, Ppk, method, n_pass, n, (n_pass/n)*100, ucl_dpmo);
end