function sys = incursion_setup_3d(opts)
%INCURSION_SETUP_3D Build 3D inclined two-world + Fibonacci rubble-mantle system.
%
%   Frames the close encounter visually as a multiverse planetary incursion
%   while grounding all physics in classical 3D Keplerian orbital mechanics
%   and Roche tidal-disruption theory.

    if nargin < 1
        opts = struct();
    end
    mass_ratio        = get_opt(opts, 'mass_ratio', 1.0);
    eccentricity      = get_opt(opts, 'eccentricity', 0.85);
    periapsis         = get_opt(opts, 'periapsis', 0.285);
    inclination_deg   = get_opt(opts, 'inclination_deg', 22.0);
    n_primary         = get_opt(opts, 'n_primary', 180);
    n_secondary       = get_opt(opts, 'n_secondary', 220);
    mantle_frac       = get_opt(opts, 'mantle_mass_fraction', 0.16);
    G                 = get_opt(opts, 'G', 1.0);
    softening         = get_opt(opts, 'softening', 0.022);
    cohesive_accel    = get_opt(opts, 'cohesive_accel', 0.045);
    seed              = get_opt(opts, 'seed', 42);

    rng(seed, 'twister');

    total_m1 = 1.0;
    total_m2 = total_m1 * mass_ratio;

    % Secondary body has slightly lower bulk density (silicate/volatile world)
    % to create crisp asymmetric tidal stripping even at equal core mass.
    r_mantle1 = 0.165;
    r_mantle2 = r_mantle1 * (mass_ratio^(1/3)) * 1.13;
    r_core1   = 0.068;
    r_core2   = r_core1 * (mass_ratio^(1/3));

    vol1 = (4/3) * pi * r_mantle1^3;
    vol2 = (4/3) * pi * r_mantle2^3;
    rho1 = total_m1 / vol1;
    rho2 = total_m2 / vol2;

    roche_rigid = r_mantle1 * (2.0 * rho1 / rho2)^(1/3);
    roche_fluid = 2.44 * r_mantle1 * (rho1 / rho2)^(1/3);

    % Keplerian incoming state in orbital plane, then inclined into 3D
    mu = G * (total_m1 + total_m2);
    p = periapsis * (1.0 + eccentricity);
    if eccentricity < 1.0
        r_apo = periapsis * (1.0 + eccentricity) / (1.0 - eccentricity);
        r_target = min(3.45 * periapsis, 0.88 * r_apo);
    else
        r_target = 3.45 * periapsis;
    end
    cos_nu = max(-1.0, min(1.0, (p / r_target - 1.0) / max(eccentricity, 1e-8)));
    nu = -acos(cos_nu);

    v_fac = sqrt(mu / p);
    vr = v_fac * eccentricity * sin(nu);
    vt = v_fac * (1.0 + eccentricity * cos(nu));

    r_orb = [r_target * cos(nu), r_target * sin(nu), 0.0];
    v_orb = [vr * cos(nu) - vt * sin(nu), vr * sin(nu) + vt * cos(nu), 0.0];

    inc = deg2rad(inclination_deg);
    Rx = [1, 0, 0;
          0, cos(inc), -sin(inc);
          0, sin(inc),  cos(inc)];
    r_rel = (Rx * r_orb.').';
    v_rel = (Rx * v_orb.').';

    f1 = total_m2 / (total_m1 + total_m2);
    f2 = total_m1 / (total_m1 + total_m2);
    r1 = -f1 * r_rel;   v1 = -f1 * v_rel;
    r2 =  f2 * r_rel;   v2 =  f2 * v_rel;

    m_mantle1 = total_m1 * mantle_frac;
    m_core1   = total_m1 - m_mantle1;
    m_mantle2 = total_m2 * mantle_frac;
    m_core2   = total_m2 - m_mantle2;

    % Build 3D Fibonacci spherical rubble shells with slight axial tilts
    [p_m1, v_m1, mass_m1] = build_sphere_shell_3d( ...
        r1, v1, m_core1, m_mantle1, r_mantle1 * 0.60, r_mantle1 * 1.05, ...
        n_primary, G, softening, 23.5, 0.28);

    [p_m2, v_m2, mass_m2] = build_sphere_shell_3d( ...
        r2, v2, m_core2, m_mantle2, r_mantle2 * 0.56, r_mantle2 * 1.05, ...
        n_secondary, G, softening, -31.0, 0.36);

    positions  = [r1; r2; p_m1; p_m2];
    velocities = [v1; v2; v_m1; v_m2];
    masses     = [m_core1; m_core2; mass_m1; mass_m2];
    labels     = [0; 1; 2 * ones(n_primary, 1); 3 * ones(n_secondary, 1)];

    % Shift to exact 3D system barycenter
    M_tot = sum(masses);
    r_cm = sum(positions .* masses, 1) / M_tot;
    v_cm = sum(velocities .* masses, 1) / M_tot;
    positions  = positions - r_cm;
    velocities = velocities - v_cm;

    sys = struct( ...
        'positions', positions, ...
        'velocities', velocities, ...
        'masses', masses, ...
        'labels', labels, ...
        'G', G, ...
        'softening', softening, ...
        'mass_ratio', mass_ratio, ...
        'eccentricity', eccentricity, ...
        'periapsis', periapsis, ...
        'inclination_deg', inclination_deg, ...
        'r_core1', r_core1, ...
        'r_core2', r_core2, ...
        'r_mantle1', r_mantle1, ...
        'r_mantle2', r_mantle2, ...
        'total_m1', total_m1, ...
        'total_m2', total_m2, ...
        'roche_rigid', roche_rigid, ...
        'roche_fluid', roche_fluid, ...
        'rho1', rho1, ...
        'rho2', rho2, ...
        'cohesive_accel', cohesive_accel ...
    );
end


function [pos, vel, m] = build_sphere_shell_3d( ...
    c_pos, c_vel, core_mass, total_mantle_mass, r_in, r_out, n_pts, G, eps, tilt_deg, spin_boost)

    if n_pts <= 0
        pos = zeros(0, 3); vel = zeros(0, 3); m = zeros(0, 1);
        return;
    end

    % Fibonacci sphere sampling across 2 concentric spherical shells
    idx = (0:(n_pts - 1)).';
    golden_angle = pi * (3 - sqrt(5));
    z_unit = 1 - (2 * idx + 1) / n_pts;
    rad_xy = sqrt(max(0.0, 1 - z_unit.^2));
    theta  = golden_angle * idx + 0.08 * (rand(n_pts, 1) - 0.5);

    local_dir = [rad_xy .* cos(theta), rad_xy .* sin(theta), z_unit];

    % Distribute particles smoothly between inner and outer shell radii
    u_r = rand(n_pts, 1);
    shell_r = r_in + (r_out - r_in) * (u_r.^0.72);
    r_local = local_dir .* shell_r;

    % Enclosed mass approximation & quasi-orbital tangential velocity
    m_enc = core_mass + total_mantle_mass * u_r;
    v_circ = sqrt(G * m_enc .* (shell_r.^2) ./ ((shell_r.^2 + eps^2).^(1.5)));
    v_mag  = v_circ .* (0.72 + spin_boost * (shell_r / r_out));

    % Tangential direction perpendicular to local spin axis [0,0,1]
    spin_vec = cross(repmat([0, 0, 1], n_pts, 1), local_dir, 2);
    sn = vecnorm(spin_vec, 2, 2);
    % Fallback near poles so no NaNs occur
    bad = sn < 0.05;
    spin_vec(bad, :) = cross(repmat([1, 0, 0], sum(bad), 1), local_dir(bad, :), 2);
    sn = max(vecnorm(spin_vec, 2, 2), 1e-8);
    t_hat = spin_vec ./ sn;

    % Add slight polar velocity perturbation for natural 3D debris spreading
    v_local = t_hat .* v_mag + 0.08 * v_mag .* randn(n_pts, 3);

    % Tilt spin axis in 3D (around y-axis)
    tilt = deg2rad(tilt_deg);
    Ry = [cos(tilt), 0, sin(tilt);
          0,         1, 0;
         -sin(tilt), 0, cos(tilt)];

    r_rot = (Ry * r_local.').';
    v_rot = (Ry * v_local.').';

    pos = c_pos + r_rot;
    vel = c_vel + v_rot;
    m   = repmat(total_mantle_mass / n_pts, n_pts, 1);
end


function val = get_opt(s, name, default_val)
    if isfield(s, name) && ~isempty(s.(name))
        val = s.(name);
    else
        val = default_val;
    end
end
