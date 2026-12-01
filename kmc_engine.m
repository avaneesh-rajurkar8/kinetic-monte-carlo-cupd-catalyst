function res = kmc_engine(geo, params)
% KMC_ENGINE Unscaled Eyring-Gillespie Kinetic Monte Carlo engine with row-sum sampling
% and real-time H* spillover depletion as Pd clusters irreversibly coke.

    % Backward compatibility if loading a pre-patch geo struct from disk
    if ~isfield(geo, 'H_supply')
        geo = surface_geometry(geo.M, geo.N_grid);
    end

    N = geo.N_grid;
    N_sites = N * N;

    % Physical constants
    kB_eV  = 8.617333262e-5;      % eV/K
    h_eV   = 4.135667696e-15;     % eV*s
    kB_SI  = 1.380649e-23;        % J/K
    NA     = 6.02214076e23;       % mol^-1
    A_site = 1.0e-19;             % m^2 per surface site

    T      = params.T;
    P_furf = max(params.P_furf, 0.0);
    P_FOL  = max(params.P_FOL,  0.0);
    P_H2   = max(params.P_H2,   0.0);

    kBT = kB_eV * T;
    nu  = kBT / h_eV;             % Eyring attempt frequency (s^-1)

    % Hertz-Knudsen impingement rates (unscaled, physical steric sticking S0)
    m_furf = 0.09608 / NA;
    m_FOL  = 0.09810 / NA;
    Z_furf = (P_furf * 1e5 * A_site) / sqrt(2 * pi * m_furf * kB_SI * T);
    Z_FOL  = (P_FOL  * 1e5 * A_site) / sqrt(2 * pi * m_FOL  * kB_SI * T);

    S0_Cu       = 1.0e-3;
    S0_Pd_furf  = 2.0e-3;
    S0_Pd_FOL   = 1.5e-3;

    k_ads_Cu      = S0_Cu      * Z_furf;
    k_ads_furf_Pd = S0_Pd_furf * Z_furf;
    k_ads_FOL_Pd  = S0_Pd_FOL  * Z_FOL;
    k_ads_Pd_tot  = k_ads_furf_Pd + k_ads_FOL_Pd;

    % Cu coordination-dependent barriers for n_Pd = 0, 1, 2, 3, 4 (BEP min at n_Pd = 2)
    E_rxn_table = [0.90, 0.81, 0.795, 0.83, 0.98];
    E_des_table = [0.76, 0.775, 0.79, 0.805, 0.82];

    idx_n = geo.n_Pd_neighbors + 1;
    k_des_Cu_map   = nu * exp(-E_des_table(idx_n) / kBT);
    k_rxn_base_map = nu * exp(-E_rxn_table(idx_n) / kBT) * sqrt(P_H2);
    k_rxn_FOL_map  = k_rxn_base_map .* geo.H_spillover_eff;

    % Dynamic spillover state (updated whenever a Pd atom cokes)
    H_supply = geo.H_supply;
    H_demand = geo.H_demand;
    K_m      = geo.K_m;
    sp_dr = [-1,  1,  0,  0, -1, -1,  1,  1, -2,  2,  0,  0];
    sp_dc = [ 0,  0, -1,  1, -1,  1, -1,  1,  0,  0, -2,  2];
    sp_w  = [1.0, 1.0, 1.0, 1.0, 0.5, 0.5, 0.5, 0.5, 0.25, 0.25, 0.25, 0.25];

    % Pd cluster rates (unscaled Eyring kinetics)
    k_des_Pd = nu * exp(-0.92 / kBT);
    k_THFA   = nu * exp(-0.82 / kBT) * sqrt(P_H2);
    k_coke   = nu * exp(-0.87 / kBT);
    k_Pd_occ = k_des_Pd + k_THFA + k_coke;

    is_Cu         = geo.is_Cu;
    is_Pd         = geo.is_Pd;
    is_Pd_cluster = geo.is_Pd_cluster;

    state = zeros(N, N, 'int8');
    rate_mat = zeros(N, N);
    rate_mat(is_Cu)         = k_ads_Cu;
    rate_mat(is_Pd_cluster) = k_ads_Pd_tot;
    row_sums = sum(rate_mat, 2);

    max_time  = params.max_time;
    max_steps = params.max_steps;

    t = 0.0;
    step = 0;
    N_FOL            = 0;
    N_THFA_from_furf = 0;
    N_THFA_from_FOL  = 0;
    N_coke_from_furf = 0;
    N_coke_from_FOL  = 0;

    while step < max_steps
        R_tot = sum(row_sums);
        if R_tot <= 0
            t = max_time;
            break;
        end

        dt = -log(rand()) / R_tot;
        if (t + dt) > max_time
            t = max_time;
            break;
        end
        t = t + dt;
        step = step + 1;

        u_site = rand() * R_tot;
        acc = 0.0;
        r = N;
        for ii = 1:N
            acc = acc + row_sums(ii);
            if acc >= u_site
                r = ii;
                break;
            end
        end

        u_col = rand() * row_sums(r);
        acc = 0.0;
        c = N;
        for jj = 1:N
            acc = acc + rate_mat(r, jj);
            if acc >= u_col
                c = jj;
                break;
            end
        end

        st = state(r, c);

        if is_Cu(r, c)
            if st == 0
                state(r, c) = 1;
                rate_mat(r, c) = k_des_Cu_map(r, c) + k_rxn_FOL_map(r, c);
            else
                if rand() * (k_des_Cu_map(r, c) + k_rxn_FOL_map(r, c)) < k_rxn_FOL_map(r, c)
                    N_FOL = N_FOL + 1;
                end
                state(r, c) = 0;
                rate_mat(r, c) = k_ads_Cu;
            end
            row_sums(r) = sum(rate_mat(r, :));

        elseif is_Pd_cluster(r, c)
            if st == 0
                if rand() * k_ads_Pd_tot < k_ads_furf_Pd
                    state(r, c) = 2;
                else
                    state(r, c) = 3;
                end
                rate_mat(r, c) = k_Pd_occ;
                row_sums(r) = sum(rate_mat(r, :));
            else
                u_ev = rand() * k_Pd_occ;
                if u_ev < k_des_Pd
                    state(r, c) = 0;
                    rate_mat(r, c) = k_ads_Pd_tot;
                    row_sums(r) = sum(rate_mat(r, :));
                elseif u_ev < (k_des_Pd + k_THFA)
                    if st == 2
                        N_THFA_from_furf = N_THFA_from_furf + 1;
                    else
                        N_THFA_from_FOL  = N_THFA_from_FOL  + 1;
                    end
                    state(r, c) = 0;
                    rate_mat(r, c) = k_ads_Pd_tot;
                    row_sums(r) = sum(rate_mat(r, :));
                else
                    if st == 2
                        N_coke_from_furf = N_coke_from_furf + 1;
                    else
                        N_coke_from_FOL  = N_coke_from_FOL  + 1;
                    end

                    % Collect newly coked Pd atoms (center + bonded uncoked Pd neighbors)
                    coked_r = zeros(1, 5);
                    coked_c = zeros(1, 5);
                    n_new = 1;
                    coked_r(1) = r;
                    coked_c(1) = c;

                    state(r, c) = -1;
                    rate_mat(r, c) = 0.0;
                    row_sums(r) = sum(rate_mat(r, :));

                    rn = [mod(r - 2, N) + 1, mod(r, N) + 1, r, r];
                    cn = [c, c, mod(c - 2, N) + 1, mod(c, N) + 1];
                    for m = 1:4
                        rr = rn(m); cc = cn(m);
                        if is_Pd(rr, cc) && state(rr, cc) ~= -1
                            state(rr, cc) = -1;
                            rate_mat(rr, cc) = 0.0;
                            row_sums(rr) = sum(rate_mat(rr, :));
                            n_new = n_new + 1;
                            coked_r(n_new) = rr;
                            coked_c(n_new) = cc;
                        end
                    end

                    % Dynamically remove poisoned Pd atoms from local H* spillover field
                    for p_idx = 1:n_new
                        rp = coked_r(p_idx);
                        cp = coked_c(p_idx);
                        for q = 1:12
                            rs = mod(rp - 1 + sp_dr(q), N) + 1;
                            cs = mod(cp - 1 + sp_dc(q), N) + 1;
                            H_supply(rs, cs) = max(0.0, H_supply(rs, cs) - sp_w(q));
                            if is_Cu(rs, cs)
                                r_loc = H_supply(rs, cs) / (H_demand(rs, cs) + 0.5);
                                eta_loc = r_loc / (K_m + r_loc);
                                k_rxn_FOL_map(rs, cs) = k_rxn_base_map(rs, cs) * eta_loc;
                                if state(rs, cs) == 1
                                    rate_mat(rs, cs) = k_des_Cu_map(rs, cs) + k_rxn_FOL_map(rs, cs);
                                    row_sums(rs) = sum(rate_mat(rs, :));
                                end
                            end
                        end
                    end
                end
            end
        end
    end

    N_THFA = N_THFA_from_furf + N_THFA_from_FOL;
    N_coke = N_coke_from_furf + N_coke_from_FOL;

    res.sim_time         = t;
    res.steps            = step;
    res.hit_max_steps    = (step >= max_steps) && (t < max_time);
    res.TOF_FOL          = N_FOL / (N_sites * t);
    res.TOF_THFA         = N_THFA / (N_sites * t);
    res.TOF_THFA_furf    = N_THFA_from_furf / (N_sites * t);
    res.TOF_THFA_FOL     = N_THFA_from_FOL  / (N_sites * t);
    res.TOF_coke         = N_coke / (N_sites * t);
    res.coked_frac       = nnz(state == -1) / N_sites;

    if (N_FOL + N_THFA) > 0
        res.selectivity = N_FOL / (N_FOL + N_THFA);
    else
        res.selectivity = 0.0;
    end
end