%RUN_INCURSION_3D One-click entrypoint for the 3D MATLAB Incursion Simulator.
%
%   Usage in MATLAB:
%     cd('.../Multiverse-Incursion-Tidal-Catastrophe-Simulator/matlab')
%     run_incursion_3d
%
%   Combines classical 3D softened Newtonian N-body dynamics (Velocity-Verlet)
%   with an Avengers: Doomsday-inspired cinematic 3D visualization.

clc;
clearvars;
close all;

script_dir = fileparts(mfilename('fullpath'));
if isempty(script_dir)
    script_dir = pwd;
end
out_dir = fullfile(script_dir, 'outputs');

opts = struct( ...
    'mass_ratio', 1.0, ...
    'eccentricity', 0.85, ...
    'periapsis', 0.285, ...
    'inclination_deg', 22.0, ...
    'n_primary', 180, ...
    'n_secondary', 220, ...
    'mantle_mass_fraction', 0.16, ...
    'G', 1.0, ...
    'softening', 0.022, ...
    'cohesive_accel', 0.045, ...
    'seed', 42 ...
);

total_time = 3.2;
steps = 3600;
dt = total_time / steps;
snapshot_every = 18;

fprintf('=== Multiverse-Incursion 3D Tidal Catastrophe Simulator (MATLAB) ===\n');
sys = incursion_setup_3d(opts);
fprintf('Particles: %d (2 cores + %d primary + %d secondary 3D shell)\n', ...
    numel(sys.masses), opts.n_primary, opts.n_secondary);
fprintf('Roche limits: rigid = %.4f  |  fluid = %.4f\n', sys.roche_rigid, sys.roche_fluid);
fprintf('Inclination: %.1f deg  |  e = %.2f  |  r_p = %.3f  |  dt = %.6f\n', ...
    opts.inclination_deg, opts.eccentricity, opts.periapsis, dt);

tic;
[times, pos_hist, vel_hist] = integrate_verlet_3d( ...
    sys.positions, sys.velocities, sys.masses, dt, steps, sys.G, sys.softening, snapshot_every);
t_int = toc;
fprintf('3D Velocity-Verlet integration finished in %.2f s (%d snapshots).\n', t_int, numel(times));

[diag, conv] = diagnostics_3d(times, pos_hist, vel_hist, sys, 720);

[d_min, i_min] = min(diag.separation);
fprintf('\n--- 3D Scientific Diagnostics Summary ---\n');
fprintf('Minimum 3D separation d_min     : %.4f at t = %.3f\n', d_min, times(i_min));
fprintf('d_min / d_R(fluid)              : %.3f\n', d_min / sys.roche_fluid);
fprintf('Peak tidal eigenvalue lambda_max: %.3f\n', max(diag.tidal_eig_max));
fprintf('Final detached mantle (primary) : %.1f%%\n', 100 * diag.detached_primary(end));
fprintf('Final detached mantle (second.) : %.1f%%\n', 100 * diag.detached_secondary(end));
fprintf('Max relative energy drift       : %.3e\n', max(diag.rel_energy_drift));
fprintf('Max relative 3D |L| drift       : %.3e\n', max(diag.rel_ang_mom_drift));
fprintf('Convergence order (dt->dt/2->/4): %.2f\n', conv.empirical_order);

tic;
files = render_incursion_3d(times, pos_hist, sys, diag, conv, out_dir, true);
t_ren = toc;
fprintf('\nRendering completed in %.2f s.\n', t_ren);
fprintf('Saved outputs:\n');
fprintf('  - %s\n', files.hero);
fprintf('  - %s\n', files.snapshots);
fprintf('  - %s\n', files.diagnostics);
if ~isempty(files.video)
    fprintf('  - %s\n', files.video);
end
