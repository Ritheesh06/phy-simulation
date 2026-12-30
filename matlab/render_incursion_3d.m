function out_files = render_incursion_3d(times, pos_hist, sys, diag, conv, out_dir, make_video)
%RENDER_INCURSION_3D Cinematic Avengers: Doomsday-style 3D MATLAB renderer.
%
%   Produces:
%     - incursion_3d_hero.png        (dramatic hero frame at peak tidal shear)
%     - incursion_3d_snapshots.png   (2x3 multi-stage 3D encounter evolution)
%     - incursion_3d_diagnostics.png (2x2 clean light verification dashboard)
%     - incursion_3d_cinematic.mp4   (or .gif fallback) with sweeping 3D camera

    if nargin < 7
        make_video = true;
    end
    if ~exist(out_dir, 'dir')
        mkdir(out_dir);
    end

    space_bg = [0.010, 0.014, 0.032];

    % Precompute procedural 3D sphere meshes and textures once for speed
    [sx, sy, sz] = sphere(42);
    [rx, ry, rz] = sphere(26);
    tex_primary   = build_earth_texture(sx, sy, sz);
    tex_secondary = build_incursion_world_texture(sx, sy, sz);

    % Fixed deterministic 3D starfield placed safely inside camera frustum
    n_snap = numel(times);
    [~, i_peri] = min(diag.separation);
    all_pts = reshape(permute(pos_hist, [1, 3, 2]), [], 3);
    q98 = prctile_simple(abs(all_pts(:)), 98.0);
    view_lim = max(1.05, min(1.75, q98 * 1.12));

    rng(777, 'twister');
    n_stars = 420;
    star_dir = randn(n_stars, 3);
    star_dir = star_dir ./ vecnorm(star_dir, 2, 2);
    star_rad = view_lim * (0.85 + 0.55 * rand(n_stars, 1));
    star_pos = star_dir .* star_rad;
    star_sz  = 1.2 + 11.0 * (rand(n_stars, 1).^3.6);
    star_t   = rand(n_stars, 1);
    star_col = (1 - star_t) .* [0.76, 0.88, 1.00] + star_t .* [1.00, 0.88, 0.68];

    % 1. Hero cinematic frame (tight zoom just after periapsis as tails erupt)
    i_hero = min(n_snap, i_peri + max(2, round(0.13 * (n_snap - i_peri))));
    hero_path = fullfile(out_dir, 'incursion_3d_hero.png');
    hero_lim = 0.92; % Tight dramatic framing centered on colliding worlds
    fig_h = figure('Visible', 'off', 'Color', space_bg, ...
                   'Position', [100, 100, 1440, 860]);
    try_set_theme(fig_h, 'dark');
    ax_h = axes('Parent', fig_h, 'Position', [0.02, 0.04, 0.96, 0.90]);
    draw_scene_3d(ax_h, i_hero, pos_hist, times, sys, diag, ...
        sx, sy, sz, rx, ry, rz, tex_primary, tex_secondary, ...
        star_pos * (hero_lim / view_lim), star_sz, star_col, hero_lim, -34, 18);

    % Clean dedicated overlay axes so titles & HUD never clip
    ov_h = axes('Parent', fig_h, 'Position', [0, 0, 1, 1], ...
                'Visible', 'off', 'XLim', [0, 1], 'YLim', [0, 1], 'HitTest', 'off');
    draw_hero_overlay(ov_h, i_hero, times, sys, diag, true);
    exportgraphics(fig_h, hero_path, 'Resolution', 180, 'BackgroundColor', space_bg);
    close(fig_h);

    % 2. 2x3 Multi-stage cinematic snapshots (cleanly clipped viewports!)
    snap_idx = unique(max(1, min(n_snap, [ ...
        1, ...
        round(i_peri * 0.68), ...
        i_peri, ...
        round(i_peri + 0.17 * (n_snap - i_peri)), ...
        round(i_peri + 0.48 * (n_snap - i_peri)), ...
        n_snap])));
    if numel(snap_idx) < 6
        snap_idx = round(linspace(1, n_snap, 6));
    end
    titles = { ...
        '1. Multiverse Approach', ...
        '2. Entering Roche Horizon', ...
        '3. Periapsis / Peak Tidal Shear', ...
        '4. Incandescent Tidal Bridge', ...
        '5. 3D Helical Debris Stream', ...
        '6. Late-Stage Catastrophe Arc'};
    az_list = [-42, -36, -30, -22, -14, -6];
    el_list = [18, 20, 17, 22, 24, 21];

    snap_path = fullfile(out_dir, 'incursion_3d_snapshots.png');
    fig_s = figure('Visible', 'off', 'Color', space_bg, ...
                   'Position', [80, 80, 1620, 1020]);
    try_set_theme(fig_s, 'dark');

    % Manual grid positions leave generous breathing room for titles & badges
    cols = 3; rows = 2;
    pw = 0.295; ph = 0.305;
    left0 = 0.038; gx = 0.020;
    bot0 = 0.055; gy = 0.130;

    for k = 1:6
        r_idx = floor((k - 1) / cols);     % 0 = top row, 1 = bottom row
        c_idx = mod(k - 1, cols);
        px = left0 + c_idx * (pw + gx);
        py = bot0 + (rows - 1 - r_idx) * (ph + gy);

        ax = axes('Parent', fig_s, 'Position', [px, py, pw, ph]);
        idx = snap_idx(k);
        panel_lim = view_lim * (0.76 + 0.26 * double(k >= 5));
        draw_scene_3d(ax, idx, pos_hist, times, sys, diag, ...
            sx, sy, sz, rx, ry, rz, tex_primary, tex_secondary, ...
            star_pos * (panel_lim / view_lim), star_sz * 0.72, star_col, ...
            panel_lim, az_list(k), el_list(k));

        % Crisp border box around each viewport
        set(ax, 'Box', 'on', 'XColor', [0.14, 0.24, 0.32], ...
            'YColor', [0.14, 0.24, 0.32], 'ZColor', [0.14, 0.24, 0.32], ...
            'XTick', [], 'YTick', [], 'ZTick', [], 'LineWidth', 0.9);

        % Explicit panel title banner above each 3D viewport (never overlaps)
        annotation(fig_s, 'textbox', [px, py + ph + 0.008, pw, 0.030], ...
            'String', titles{k}, 'Color', [0.94, 0.97, 1.0], ...
            'FontSize', 11.2, 'FontWeight', 'bold', 'FontName', 'Segoe UI', ...
            'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'middle');

        % Panel caption badge strictly below the 3D viewport
        d_now = diag.separation(idx);
        if d_now <= sys.roche_fluid
            badge = 'INSIDE ROCHE';
            bcol = [1.0, 0.38, 0.48];
            becol = [0.75, 0.22, 0.30];
        else
            badge = 'ORBITAL PASS';
            bcol = [0.46, 0.90, 0.78];
            becol = [0.16, 0.45, 0.42];
        end
        annotation(fig_s, 'textbox', [px + 0.015, py - 0.036, pw - 0.03, 0.028], ...
            'String', sprintf('t = %.2f   |   d = %.3f   [%s]', times(idx), d_now, badge), ...
            'Color', bcol, 'BackgroundColor', [0.016, 0.028, 0.058], ...
            'EdgeColor', becol, 'LineWidth', 0.9, 'FontName', 'Consolas', ...
            'FontSize', 8.5, 'FontWeight', 'bold', ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
    end

    % Figure-level title banner
    annotation(fig_s, 'textbox', [0.03, 0.935, 0.94, 0.045], ...
        'String', 'Multiverse-Incursion Tidal Catastrophe Simulator  —  3D Encounter Evolution', ...
        'Color', [0.96, 0.98, 1.0], 'FontSize', 17, 'FontWeight', 'bold', ...
        'FontName', 'Segoe UI', 'EdgeColor', 'none', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
    annotation(fig_s, 'textbox', [0.03, 0.892, 0.94, 0.030], ...
        'String', sprintf( ...
            'q = M₂/M₁ = %.2f   |   e = %.2f   |   i = %.1f°   |   d_R(fluid) = %.3f   |   d_R(rigid) = %.3f   |   Emerald ring = incursion marker & Roche zone', ...
            sys.mass_ratio, sys.eccentricity, sys.inclination_deg, sys.roche_fluid, sys.roche_rigid), ...
        'Color', [0.58, 0.78, 0.84], 'FontSize', 10.2, ...
        'FontName', 'Segoe UI', 'EdgeColor', 'none', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');

    exportgraphics(fig_s, snap_path, 'Resolution', 180, 'BackgroundColor', space_bg);
    close(fig_s);

    % 3. Scientific verification dashboard (explicit LIGHT theme for PDF report)
    diag_path = fullfile(out_dir, 'incursion_3d_diagnostics.png');
    render_diagnostics_dashboard(diag, conv, sys, diag_path);

    % 4. Cinematic 3D Animation (MP4 with graceful GIF fallback)
    video_path = '';
    if make_video
        video_path = render_cinematic_video( ...
            times, pos_hist, sys, diag, sx, sy, sz, rx, ry, rz, ...
            tex_primary, tex_secondary, star_pos, star_sz, star_col, view_lim, out_dir, space_bg);
    end

    out_files = struct( ...
        'hero', hero_path, ...
        'snapshots', snap_path, ...
        'diagnostics', diag_path, ...
        'video', video_path ...
    );
end


function draw_scene_3d(ax, idx, pos_hist, ~, sys, diag, ...
    sx, sy, sz, rx, ry, rz, tex_primary, tex_secondary, ...
    star_pos, star_sz, star_col, view_lim, az_deg, el_deg)

    cla(ax);
    set(ax, 'Color', [0.010, 0.014, 0.032], ...
        'XColor', 'none', 'YColor', 'none', 'ZColor', 'none', ...
        'Projection', 'perspective', 'Box', 'off', 'Clipping', 'on');
    hold(ax, 'on');

    pos = pos_hist(:, :, idx);
    r1 = pos(1, :);
    r2 = pos(2, :);
    d_now = diag.separation(idx);
    in_roche = d_now <= sys.roche_fluid;

    % Starfield clipped cleanly inside the panel bounds
    in_box = all(abs(star_pos) < view_lim * 0.99, 2);
    sp = star_pos(in_box, :);
    if ~isempty(sp)
        scatter3(ax, sp(:,1), sp(:,2), sp(:,3), star_sz(in_box), star_col(in_box,:), ...
            'filled', 'MarkerFaceAlpha', 0.72, 'MarkerEdgeColor', 'none');
    end

    % Subtle emerald Multiverse Incursion Rift Ring (artistic scenario marker)
    th = linspace(0, 2*pi, 160);
    rift_r = sys.roche_fluid * (1.28 + 0.14 * double(in_roche));
    ring_x = rift_r * cos(th);
    ring_y = rift_r * sin(th) * cosd(18);
    ring_z = rift_r * sin(th) * sind(18);
    rift_col = [0.08, 0.90, 0.66];
    if in_roche
        rift_col = [0.22, 1.00, 0.62];
    end
    plot3(ax, ring_x, ring_y, ring_z, 'Color', [rift_col, 0.22], 'LineWidth', 6.0);
    plot3(ax, ring_x, ring_y, ring_z, 'Color', [rift_col, 0.72], 'LineWidth', 1.4);

    % Faint outer counter-rotating dimensional halo ring
    ring2_r = rift_r * 1.16;
    plot3(ax, ring2_r * cos(th), ring2_r * sin(th) * cosd(-28), ring2_r * sin(th) * sind(-28), ...
        'Color', [0.10, 0.72, 0.92, 0.20], 'LineWidth', 1.0, 'LineStyle', '--');

    % 3D orbital history ribbons
    p1_tr = squeeze(pos_hist(1, :, 1:idx)).';
    p2_tr = squeeze(pos_hist(2, :, 1:idx)).';
    if idx == 1
        p1_tr = r1; p2_tr = r2;
    end
    plot3(ax, p1_tr(:,1), p1_tr(:,2), p1_tr(:,3), 'Color', [0.22, 0.80, 1.0, 0.55], 'LineWidth', 1.6);
    plot3(ax, p2_tr(:,1), p2_tr(:,2), p2_tr(:,3), 'Color', [1.0, 0.44, 0.16, 0.55], 'LineWidth', 1.6);

    % Translucent 3D Fluid Roche sphere around Primary core
    roche_col = [0.10, 0.86, 0.72];
    roche_alpha = 0.04;
    edge_alpha = 0.13;
    if in_roche
        roche_col = [1.0, 0.22, 0.36];
        roche_alpha = 0.07;
        edge_alpha = 0.24;
    end
    surf(ax, r1(1) + sys.roche_fluid * rx, r1(2) + sys.roche_fluid * ry, r1(3) + sys.roche_fluid * rz, ...
        'FaceColor', roche_col, 'FaceAlpha', roche_alpha, ...
        'EdgeColor', roche_col, 'EdgeAlpha', edge_alpha, 'LineWidth', 0.4);

    % Slightly enlarged rendered globe radius (purely visual clarity vs point mass)
    g1 = sys.r_core1 * 1.18;
    g2 = sys.r_core2 * 1.18;

    % Primary Earth + cyan/emerald Fresnel glow shells
    surf(ax, r1(1) + g1 * sx, r1(2) + g1 * sy, r1(3) + g1 * sz, ...
        'CData', tex_primary, 'FaceColor', 'texturemap', 'EdgeColor', 'none', ...
        'FaceLighting', 'gouraud', 'AmbientStrength', 0.45, 'DiffuseStrength', 0.82, ...
        'SpecularStrength', 0.28, 'SpecularExponent', 12);
    surf(ax, r1(1) + g1 * 1.24 * rx, r1(2) + g1 * 1.24 * ry, r1(3) + g1 * 1.24 * rz, ...
        'FaceColor', [0.18, 0.88, 1.0], 'FaceAlpha', 0.18, 'EdgeColor', 'none', 'FaceLighting', 'none');
    surf(ax, r1(1) + g1 * 1.52 * rx, r1(2) + g1 * 1.52 * ry, r1(3) + g1 * 1.52 * rz, ...
        'FaceColor', [0.06, 0.94, 0.66], 'FaceAlpha', 0.06, 'EdgeColor', 'none', 'FaceLighting', 'none');

    % Secondary Volcanic Counter-Earth + fiery corona shells
    surf(ax, r2(1) + g2 * sx, r2(2) + g2 * sy, r2(3) + g2 * sz, ...
        'CData', tex_secondary, 'FaceColor', 'texturemap', 'EdgeColor', 'none', ...
        'FaceLighting', 'gouraud', 'AmbientStrength', 0.50, 'DiffuseStrength', 0.78, ...
        'SpecularStrength', 0.22, 'SpecularExponent', 10);
    surf(ax, r2(1) + g2 * 1.26 * rx, r2(2) + g2 * 1.26 * ry, r2(3) + g2 * 1.26 * rz, ...
        'FaceColor', [1.0, 0.36, 0.10], 'FaceAlpha', 0.20, 'EdgeColor', 'none', 'FaceLighting', 'none');
    surf(ax, r2(1) + g2 * 1.56 * rx, r2(2) + g2 * 1.56 * ry, r2(3) + g2 * 1.56 * rz, ...
        'FaceColor', [0.96, 0.18, 0.30], 'FaceAlpha', 0.07, 'EdgeColor', 'none', 'FaceLighting', 'none');

    % Luminous tidal energy bridge arc while inside Roche limit
    if in_roche
        s_arc = linspace(0, 1, 30).';
        mid_off = (1 - (2*s_arc - 1).^2) * 0.045 .* [0, 0, 1];
        arc_pts = (1 - s_arc) .* r1 + s_arc .* r2 + mid_off;
        plot3(ax, arc_pts(:,1), arc_pts(:,2), arc_pts(:,3), ...
            'Color', [0.42, 1.0, 0.84, 0.30], 'LineWidth', 10.0);
        plot3(ax, arc_pts(:,1), arc_pts(:,2), arc_pts(:,3), ...
            'Color', [0.94, 1.0, 0.98, 0.88], 'LineWidth', 1.8);
    end

    % 3D Rubble-mantle particles with fake-bloom glow + detachment ignition
    m1 = (sys.labels == 2);
    m2 = (sys.labels == 3);
    det_now = diag.detached_mask(:, idx);

    draw_glow_particles(ax, pos(m1 & ~det_now, :), [0.22, 0.84, 1.0],  54, 13, 0.17, 0.88);
    draw_glow_particles(ax, pos(m1 &  det_now, :), [0.58, 1.0, 0.90],  96, 20, 0.22, 0.96);

    draw_glow_particles(ax, pos(m2 & ~det_now, :), [1.0, 0.58, 0.18],  54, 13, 0.17, 0.88);
    draw_glow_particles(ax, pos(m2 &  det_now, :), [1.0, 0.28, 0.26],  98, 20, 0.22, 0.96);

    light('Parent', ax, 'Position', [-2.5, -2.0, 2.2], 'Style', 'infinite', 'Color', [0.82, 0.96, 1.0]);
    light('Parent', ax, 'Position', [ 2.6,  1.4, -0.8], 'Style', 'infinite', 'Color', [1.0, 0.58, 0.36]);

    axis(ax, 'equal');
    daspect(ax, [1, 1, 1]);
    xlim(ax, [-view_lim, view_lim]);
    ylim(ax, [-view_lim, view_lim]);
    zlim(ax, [-view_lim * 0.80, view_lim * 0.80]);
    view(ax, az_deg, el_deg);
end


function draw_hero_overlay(ov, idx, times, sys, diag, show_title)
    d_now = diag.separation(idx);
    in_roche = d_now <= sys.roche_fluid;
    if in_roche
        status_str = 'CRITICAL: ROCHE LIMIT BREACHED';
        status_col = [1.0, 0.36, 0.46];
        edge_col   = [0.85, 0.24, 0.34];
    else
        status_str = 'ACTIVE INCURSION  //  TIDAL DISPERSAL';
        status_col = [0.28, 0.96, 0.74];
        edge_col   = [0.16, 0.56, 0.52];
    end

    if show_title
        text(ov, 0.032, 0.942, 'MULTIVERSE INCURSION  //  3D TIDAL CATASTROPHE', ...
            'Color', [0.96, 0.98, 1.0], 'FontSize', 17, 'FontWeight', 'bold', ...
            'FontName', 'Segoe UI', 'VerticalAlignment', 'top');
        text(ov, 0.032, 0.892, 'Avengers: Doomsday-inspired 3D visualization  |  Pure Newtonian Velocity-Verlet N-body Physics', ...
            'Color', [0.56, 0.80, 0.85], 'FontSize', 10.5, ...
            'FontName', 'Segoe UI', 'VerticalAlignment', 'top');
    end

    hud_str = sprintf([ ...
        '%s\n' ...
        't = %5.2f   |   d(t) = %.3f   |   d_R(fluid) = %.3f\n' ...
        'Detached: Earth %.1f%%   |   Counter-Earth %.1f%%\n' ...
        '|ΔE/E₀| = %.2e   |   ||ΔL||/||L₀|| = %.2e'], ...
        status_str, times(idx), d_now, sys.roche_fluid, ...
        100 * diag.detached_primary(idx), 100 * diag.detached_secondary(idx), ...
        diag.rel_energy_drift(idx), diag.rel_ang_mom_drift(idx));

    text(ov, 0.032, 0.042, hud_str, 'VerticalAlignment', 'bottom', ...
        'FontName', 'Consolas', 'FontSize', 9.5, 'Color', status_col, ...
        'BackgroundColor', [0.015, 0.025, 0.055], 'EdgeColor', edge_col, ...
        'LineWidth', 1.1, 'Margin', 8);

    % Subtle legend in bottom-right corner
    leg_str = sprintf([ ...
        'Cyan Globe: Primary Earth  |  Amber Globe: Counter-Earth\n' ...
        'Emerald Ring: Incursion Marker  |  Mesh Sphere: Fluid Roche Limit']);
    text(ov, 0.968, 0.042, leg_str, 'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'bottom', 'FontName', 'Segoe UI', 'FontSize', 8.8, ...
        'Color', [0.64, 0.78, 0.84], 'BackgroundColor', [0.015, 0.025, 0.055], ...
        'EdgeColor', [0.16, 0.30, 0.36], 'LineWidth', 0.8, 'Margin', 6);
end


function draw_glow_particles(ax, pts, rgb, glow_sz, core_sz, glow_a, core_a)
    if isempty(pts)
        return;
    end
    scatter3(ax, pts(:,1), pts(:,2), pts(:,3), glow_sz, rgb, 'filled', ...
        'MarkerFaceAlpha', glow_a, 'MarkerEdgeColor', 'none');
    scatter3(ax, pts(:,1), pts(:,2), pts(:,3), core_sz, ...
        min(1.0, rgb + 0.30), 'filled', ...
        'MarkerFaceAlpha', core_a, 'MarkerEdgeColor', 'none');
end


function tex = build_earth_texture(sx, sy, sz)
    lon = atan2(sy, sx);
    lat = asin(max(-1.0, min(1.0, sz)));
    n = 0.45 * sin(3.0 * lon + 1.2 * lat) .* cos(2.4 * lat) ...
      + 0.30 * sin(5.5 * lon - 2.8 * lat + 0.8) ...
      + 0.18 * cos(9.0 * lon + 6.0 * lat);
    land = n > 0.14;
    ice  = abs(lat) > 1.22;

    r = 0.05 + 0.14 * land + 0.82 * ice;
    g = 0.28 + 0.44 * land + 0.66 * ice;
    b = 0.72 - 0.40 * land + 0.26 * ice;
    clouds = max(0.0, sin(4.0 * lon + 5.0 * lat + 1.1) .* cos(3.0 * lat - 2.0 * lon) - 0.42);
    r = min(1.0, r + 0.72 * clouds);
    g = min(1.0, g + 0.78 * clouds);
    b = min(1.0, b + 0.82 * clouds);
    tex = cat(3, r, g, b);
end


function tex = build_incursion_world_texture(sx, sy, sz)
    lon = atan2(sy, sx);
    lat = asin(max(-1.0, min(1.0, sz)));
    f1 = abs(sin(3.5 * lon + 2.2 * lat + 0.4 * cos(5.0 * lat)));
    f2 = abs(cos(6.0 * lon - 4.0 * lat + 0.6 * sin(3.0 * lon)));
    veins = exp(-((min(f1, f2)).^2) / 0.0085);

    r = min(1.0, 0.18 + 0.92 * veins);
    g = min(1.0, 0.07 + 0.44 * (veins.^1.35));
    b = min(1.0, 0.09 + 0.14 * (veins.^2.2));
    tex = cat(3, r, g, b);
end


function render_diagnostics_dashboard(diag, conv, sys, out_path)
    fig = figure('Visible', 'off', 'Color', 'white', 'Position', [100, 100, 1480, 920]);
    try_set_theme(fig, 'light');

    tlo = tiledlayout(fig, 2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
    title(tlo, '3D Velocity-Verlet Verification: Roche Crossing, Tidal Tensor & Conservation Laws', ...
        'FontSize', 14.5, 'FontWeight', 'bold', 'Color', [0.06, 0.09, 0.16]);

    t = diag.times;
    ink = [0.08, 0.11, 0.18];

    % Panel 1: Separation vs Roche limits
    ax1 = nexttile(tlo, 1);
    style_light_ax(ax1, ink);
    plot(ax1, t, diag.separation, 'Color', [0.06, 0.09, 0.16], 'LineWidth', 2.2); hold(ax1, 'on');
    yline(ax1, sys.roche_fluid, '--', 'Color', [0.88, 0.11, 0.28], 'LineWidth', 1.8);
    yline(ax1, sys.roche_rigid, ':',  'Color', [0.49, 0.23, 0.93], 'LineWidth', 1.8);
    [d_min, i_min] = min(diag.separation);
    scatter(ax1, t(i_min), d_min, 68, [0.88, 0.11, 0.28], 'filled');
    text(ax1, t(i_min) + 0.30, d_min + 0.34, sprintf('d_{min} = %.3f (t = %.2f)', d_min, t(i_min)), ...
        'FontSize', 9.2, 'Color', ink, ...
        'BackgroundColor', [1.0, 0.94, 0.95], 'EdgeColor', [0.95, 0.44, 0.52]);
    xlabel(ax1, 'Time t', 'Color', ink, 'FontWeight', 'bold');
    ylabel(ax1, '3D Separation d(t)', 'Color', ink, 'FontWeight', 'bold');
    title(ax1, '3D Core Separation vs. Roche Limits', 'FontWeight', 'bold', 'Color', ink);
    lg1 = legend(ax1, {'d(t)', sprintf('Fluid d_R = %.3f', sys.roche_fluid), ...
        sprintf('Rigid d_R = %.3f', sys.roche_rigid), 'Periapsis'}, 'Location', 'northwest');
    style_light_legend(lg1, ink);

    % Panel 2: 3D Tidal Tensor eigenvalues & detached fraction
    ax2 = nexttile(tlo, 2);
    style_light_ax(ax2, ink);
    yyaxis(ax2, 'left');
    plot(ax2, t, diag.tidal_eig_max, 'Color', [0.01, 0.52, 0.78], 'LineWidth', 2.0);
    ylabel(ax2, 'Max stretching eigenvalue \lambda_{max}', 'FontWeight', 'bold');
    ax2.YColor = [0.01, 0.52, 0.78];
    yyaxis(ax2, 'right');
    plot(ax2, t, 100 * diag.detached_primary, '--', 'Color', [0.03, 0.57, 0.70], 'LineWidth', 1.8); hold(ax2, 'on');
    plot(ax2, t, 100 * diag.detached_secondary, '-.', 'Color', [0.92, 0.35, 0.05], 'LineWidth', 2.0);
    ylabel(ax2, 'Detached 3D Mantle (%)', 'FontWeight', 'bold');
    ax2.YColor = [0.92, 0.35, 0.05];
    ylim(ax2, [-3, 105]);
    xlabel(ax2, 'Time t', 'Color', ink, 'FontWeight', 'bold');
    title(ax2, '3D Tidal Tensor & Mantle Detachment', 'FontWeight', 'bold', 'Color', ink);
    lg2 = legend(ax2, {'\lambda_{max}(t)', 'Primary (%)', 'Secondary (%)'}, 'Location', 'east');
    style_light_legend(lg2, ink);

    % Panel 3: Energy & 3D Angular Momentum drift
    ax3 = nexttile(tlo, 3);
    style_light_ax(ax3, ink);
    semilogy(ax3, t, max(diag.rel_energy_drift, 1e-16), 'Color', [0.86, 0.15, 0.15], 'LineWidth', 1.8); hold(ax3, 'on');
    semilogy(ax3, t, max(diag.rel_ang_mom_drift, 1e-16), 'Color', [0.02, 0.59, 0.41], 'LineWidth', 1.8);
    xlabel(ax3, 'Time t', 'Color', ink, 'FontWeight', 'bold');
    ylabel(ax3, 'Relative Drift (log scale)', 'Color', ink, 'FontWeight', 'bold');
    title(ax3, 'Symplectic Conservation Drift (E and 3D |L|)', 'FontWeight', 'bold', 'Color', ink);
    lg3 = legend(ax3, {'|E(t) - E_0| / |E_0|', '||L(t) - L_0|| / ||L_0||'}, 'Location', 'best');
    style_light_legend(lg3, ink);

    % Panel 4: Time-step refinement convergence
    ax4 = nexttile(tlo, 4);
    style_light_ax(ax4, ink);
    dts = conv.dt;
    errs = conv.max_rel_energy_error;
    ref = errs(1) * (dts / dts(1)).^2;
    loglog(ax4, dts, errs, 'o-', 'Color', [0.49, 0.23, 0.93], 'LineWidth', 2.2, 'MarkerSize', 7); hold(ax4, 'on');
    loglog(ax4, dts, ref, '--', 'Color', [0.39, 0.45, 0.55], 'LineWidth', 1.6);
    text(ax4, 0.08, 0.84, sprintf('Empirical order ≈ %.2f', conv.empirical_order), ...
        'Units', 'normalized', 'FontSize', 10, 'FontWeight', 'bold', ...
        'Color', [0.36, 0.13, 0.71], 'BackgroundColor', [0.96, 0.95, 1.0], ...
        'EdgeColor', [0.77, 0.71, 0.99]);
    xlabel(ax4, 'Time step \Deltat (log scale)', 'Color', ink, 'FontWeight', 'bold');
    ylabel(ax4, 'Max |E - E_0| / |E_0| (log scale)', 'Color', ink, 'FontWeight', 'bold');
    title(ax4, 'Time-Step Refinement (dt \rightarrow dt/2 \rightarrow dt/4)', 'FontWeight', 'bold', 'Color', ink);
    lg4 = legend(ax4, {'Measured error', 'Reference O(\Deltat^2)'}, 'Location', 'southeast');
    style_light_legend(lg4, ink);

    exportgraphics(fig, out_path, 'Resolution', 180, 'BackgroundColor', 'white');
    close(fig);
end


function style_light_ax(ax, ink)
    set(ax, 'Color', 'white', 'XColor', ink, 'YColor', ink, ...
        'GridColor', [0.75, 0.78, 0.82], 'GridAlpha', 0.45, ...
        'MinorGridAlpha', 0.25, 'Box', 'on', 'LineWidth', 0.9);
    grid(ax, 'on');
end


function style_light_legend(lg, ink)
    set(lg, 'Color', 'white', 'TextColor', ink, 'EdgeColor', [0.78, 0.81, 0.85]);
end


function try_set_theme(fig, mode_str)
    try
        theme(fig, mode_str);
    catch
        % Older MATLAB releases without theme() ignore silently
    end
end


function video_path = render_cinematic_video( ...
    times, pos_hist, sys, diag, sx, sy, sz, rx, ry, rz, ...
    tex_primary, tex_secondary, star_pos, star_sz, star_col, view_lim, out_dir, space_bg)

    n_snap = numel(times);
    n_frames = min(96, n_snap);
    frame_indices = round(linspace(1, n_snap, n_frames));

    mp4_path = fullfile(out_dir, 'incursion_3d_cinematic.mp4');
    gif_path = fullfile(out_dir, 'incursion_3d_cinematic.gif');

    use_mp4 = false;
    vw = [];
    try
        vw = VideoWriter(mp4_path, 'MPEG-4');
        vw.FrameRate = 20;
        vw.Quality = 92;
        open(vw);
        use_mp4 = true;
        video_path = mp4_path;
    catch
        video_path = gif_path;
    end

    fig = figure('Visible', 'off', 'Color', space_bg, 'Position', [100, 100, 1120, 700]);
    try_set_theme(fig, 'dark');
    ax = axes('Parent', fig, 'Position', [0.02, 0.05, 0.96, 0.90]);
    ov = axes('Parent', fig, 'Position', [0, 0, 1, 1], ...
              'Visible', 'off', 'XLim', [0, 1], 'YLim', [0, 1], 'HitTest', 'off');

    for k = 1:n_frames
        idx = frame_indices(k);
        frac = (k - 1) / max(n_frames - 1, 1);
        az = -52 + 52 * frac;
        el = 15 + 10 * sin(pi * frac);
        cam_lim = view_lim * (0.68 + 0.30 * frac);

        draw_scene_3d(ax, idx, pos_hist, times, sys, diag, ...
            sx, sy, sz, rx, ry, rz, tex_primary, tex_secondary, ...
            star_pos * (cam_lim / view_lim), star_sz * 0.85, star_col, cam_lim, az, el);
        cla(ov);
        draw_hero_overlay(ov, idx, times, sys, diag, false);
        drawnow;

        fr = getframe(fig);
        if use_mp4
            writeVideo(vw, fr);
        else
            [im, cm] = rgb2ind(frame2im(fr), 256);
            if k == 1
                imwrite(im, cm, gif_path, 'gif', 'LoopCount', Inf, 'DelayTime', 0.05);
            else
                imwrite(im, cm, gif_path, 'gif', 'WriteMode', 'append', 'DelayTime', 0.05);
            end
        end
    end

    if use_mp4
        close(vw);
    end
    close(fig);
end


function val = prctile_simple(x, p)
    xs = sort(x(:));
    k = max(1, min(numel(xs), round((p / 100) * numel(xs))));
    val = xs(k);
end
