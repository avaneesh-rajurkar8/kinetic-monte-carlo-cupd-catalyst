function geo = surface_geometry(chrom_or_M, N_grid, N_tile)
% SURFACE_GEOMETRY Builds periodic Cu/Pd surface descriptors on an N_grid x N_grid lattice.
% Exports H_supply, H_demand, and K_m so kmc_engine can update H* spillover dynamically upon coking.

    if nargin < 2, N_grid = 64; end
    if nargin < 3, N_tile = 8;  end

    if isequal(size(chrom_or_M), [N_grid, N_grid])
        M = double(chrom_or_M > 0.5);
    else
        tile = reshape(double(chrom_or_M > 0.5), N_tile, N_tile);
        reps = N_grid / N_tile;
        if mod(N_grid, N_tile) ~= 0
            error('N_grid (%d) must be an integer multiple of N_tile (%d).', N_grid, N_tile);
        end
        M = repmat(tile, reps, reps);
    end

    geo.M           = M;
    geo.N_grid      = N_grid;
    geo.is_Pd       = (M == 1);
    geo.is_Cu       = (M == 0);
    geo.pd_fraction = mean(M(:));

    % 4-neighbor (von Neumann) periodic Pd coordination count
    geo.n_Pd_neighbors = circshift(M, [ 1,  0]) + circshift(M, [-1,  0]) + ...
                         circshift(M, [ 0,  1]) + circshift(M, [ 0, -1]);

    % Flat eta^5 ensemble sites: Pd atoms with >= 3 Pd neighbors (4+ atom Pd clusters)
    geo.is_Pd_cluster = geo.is_Pd & (geo.n_Pd_neighbors >= 3);

    % Local H* spillover supply-demand field (periodic 5x5 distance-weighted kernel)
    kernel = [0.00, 0.00, 0.25, 0.00, 0.00; ...
              0.00, 0.50, 1.00, 0.50, 0.00; ...
              0.25, 1.00, 0.00, 1.00, 0.25; ...
              0.00, 0.50, 1.00, 0.50, 0.00; ...
              0.00, 0.00, 0.25, 0.00, 0.00];

    pad_idx = [N_grid-1, N_grid, 1:N_grid, 1, 2];
    Pd_pad  = M(pad_idx, pad_idx);
    Cu_pad  = double(geo.is_Cu(pad_idx, pad_idx));

    H_supply = conv2(Pd_pad, kernel, 'valid');
    H_demand = conv2(Cu_pad, kernel, 'valid');

    K_m = 0.08;
    ratio = H_supply ./ (H_demand + 0.5);

    geo.H_supply        = H_supply;
    geo.H_demand        = H_demand;
    geo.K_m             = K_m;
    geo.H_spillover_eff = ratio ./ (K_m + ratio);
end