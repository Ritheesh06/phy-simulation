function [diag, conv] = diagnostics_3d(times, pos_hist, vel_hist, sys, conv_base_steps)
%DIAGNOSTICS_3D 3D conservation laws, tidal tensor eigenvalues, & dt-convergence.

    if nargin < 5 || isempty(conv_base_steps)
        conv_base_steps = 360;
    end

    n_snap = numel(times);
    m = sys.masses;
    G = sys.G;
    eps = sys.softening;
    labels = sys.labels;

    mask_m1 = (labels == 2);
    mask_m2 = (labels == 3);
    n_m1 = max(sum(mask_m1), 1);
    n_m2 = max(sum(mask_m2), 1);

    K = zeros(n_snap, 1);
    U = zeros(n_snap, 1);
    L_vec = zeros(n_snap, 3);
    sep = zeros(n_snap, 1);
    eig_max = zeros(n_snap, 1);
    eig_min = zeros(n_snap, 1);
    det1_frac = zeros(n_snap, 1);
    det2_frac = zeros(n_snap, 1);
    detached_mask = false(size(pos_hist, 1), n_snap);

    for s = 1:n_snap
        r = pos_hist(:, :, s);
        v = vel_hist(:, :, s);

        K(s) = 0.5 * sum(m .* sum(v.^2, 2));
        U(s) = potential_energy_3d(r, m, G, eps);
        L_vec(s, :) = sum(m .* cross(r, v, 2), 1);

        rel = r(2, :) - r(1, :);
        d = norm(rel);
        sep(s) = d;

        % 3D Newtonian tidal tensor eigenvalues (radial stretch + 2x compression)
        r_sq = d^2 + eps^2;
        T_mat = (G * sys.total_m1 / (r_sq^2.5)) * (3 * (rel.' * rel) - r_sq * eye(3));
        ev = eig(T_mat);
        eig_max(s) = max(ev);
        eig_min(s) = min(ev);

        d_eff = max(d, eps);

        if any(mask_m1)
            rl1 = vecnorm(r(mask_m1, :) - r(1, :), 2, 2);
            at1 = 2 * G * sys.total_m2 * rl1 / (d_eff^3);
            as1 = G * sys.total_m1 ./ (rl1.^2 + eps^2) + sys.cohesive_accel;
            d1 = (at1 > as1) | (rl1 > 1.35 * sys.r_mantle1);
            det1_frac(s) = sum(d1) / n_m1;
            detached_mask(mask_m1, s) = d1;
        end

        if any(mask_m2)
            rl2 = vecnorm(r(mask_m2, :) - r(2, :), 2, 2);
            at2 = 2 * G * sys.total_m1 * rl2 / (d_eff^3);
            as2 = G * sys.total_m2 ./ (rl2.^2 + eps^2) + sys.cohesive_accel;
            d2 = (at2 > as2) | (rl2 > 1.35 * sys.r_mantle2);
            det2_frac(s) = sum(d2) / n_m2;
            detached_mask(mask_m2, s) = d2;
        end
    end

    E = K + U;
    E0 = E(1);
    L0 = L_vec(1, :);
    L0_norm = max(norm(L0), 1e-12);

    rel_E_drift = abs(E - E0) / max(abs(E0), 1e-12);
    rel_L_drift = vecnorm(L_vec - L0, 2, 2) / L0_norm;

    diag = struct( ...
        'times', times, ...
        'kinetic', K, ...
        'potential', U, ...
        'total_energy', E, ...
        'rel_energy_drift', rel_E_drift, ...
        'angular_momentum_vec', L_vec, ...
        'rel_ang_mom_drift', rel_L_drift, ...
        'separation', sep, ...
        'tidal_eig_max', eig_max, ...
        'tidal_eig_min', eig_min, ...
        'detached_primary', det1_frac, ...
        'detached_secondary', det2_frac, ...
        'detached_mask', detached_mask ...
    );

    % Time-step refinement convergence check (dt -> dt/2 -> dt/4)
    conv_T = min(times(end), 1.35);
    factors = [1, 2, 4];
    dts = zeros(1, numel(factors));
    max_err_E = zeros(1, numel(factors));
    max_err_L = zeros(1, numel(factors));

    for k = 1:numel(factors)
        n_steps = conv_base_steps * factors(k);
        dt_k = conv_T / n_steps;
        snap_k = max(1, floor(n_steps / 25));
        [~, ph, vh] = integrate_verlet_3d( ...
            sys.positions, sys.velocities, sys.masses, dt_k, n_steps, G, eps, snap_k);

        ek = zeros(size(ph, 3), 1);
        lk = zeros(size(ph, 3), 3);
        for j = 1:size(ph, 3)
            ek(j) = 0.5 * sum(m .* sum(vh(:, :, j).^2, 2)) + ...
                    potential_energy_3d(ph(:, :, j), m, G, eps);
            lk(j, :) = sum(m .* cross(ph(:, :, j), vh(:, :, j), 2), 1);
        end
        dts(k) = dt_k;
        max_err_E(k) = max(abs(ek - E0) / max(abs(E0), 1e-12));
        max_err_L(k) = max(vecnorm(lk - L0, 2, 2) / L0_norm);
    end

    p = polyfit(log(dts), log(max(max_err_E, 1e-16)), 1);
    conv = struct( ...
        'dt', dts, ...
        'max_rel_energy_error', max_err_E, ...
        'max_rel_ang_mom_error', max_err_L, ...
        'empirical_order', p(1) ...
    );
end


function U = potential_energy_3d(pos, masses, G, softening)
    dx = pos(:, 1) - pos(:, 1).';
    dy = pos(:, 2) - pos(:, 2).';
    dz = pos(:, 3) - pos(:, 3).';
    inv_r = 1.0 ./ sqrt(dx.^2 + dy.^2 + dz.^2 + softening^2);
    mm = masses * (masses.');
    U = -G * sum(sum(triu(mm .* inv_r, 1)));
end
