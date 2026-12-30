function [times, pos_hist, vel_hist] = integrate_verlet_3d(pos0, vel0, masses, dt, steps, G, softening, snapshot_every)
%INTEGRATE_VERLET_3D Symplectic 3D Velocity-Verlet (kick-drift-kick) integrator.
%
%   Preserves phase-space volume, is time-reversible, and yields O(dt^2)
%   global convergence with bounded long-term energy oscillations.

    if nargin < 8 || isempty(snapshot_every)
        snapshot_every = max(1, floor(steps / 180));
    end

    r = double(pos0);
    v = double(vel0);
    m = double(masses(:));
    a = compute_accelerations_3d(r, m, G, softening);

    saved_steps = unique([0:snapshot_every:steps, steps]);
    n_snap = numel(saved_steps);
    N = size(r, 1);

    times = zeros(n_snap, 1);
    pos_hist = zeros(N, 3, n_snap);
    vel_hist = zeros(N, 3, n_snap);

    % Logical lookup for fast snapshot check
    save_mask = false(1, steps + 1);
    save_mask(saved_steps + 1) = true;

    snap_idx = 1;
    times(snap_idx) = 0.0;
    pos_hist(:, :, snap_idx) = r;
    vel_hist(:, :, snap_idx) = v;
    snap_idx = snap_idx + 1;

    half_dt = 0.5 * dt;
    for step = 1:steps
        v_half = v + half_dt * a;
        r = r + dt * v_half;
        a = compute_accelerations_3d(r, m, G, softening);
        v = v_half + half_dt * a;

        if save_mask(step + 1)
            times(snap_idx) = step * dt;
            pos_hist(:, :, snap_idx) = r;
            vel_hist(:, :, snap_idx) = v;
            snap_idx = snap_idx + 1;
        end
    end
end
