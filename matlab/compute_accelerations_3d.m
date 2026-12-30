function acc = compute_accelerations_3d(pos, masses, G, softening);

%COMPUTE_ACCELERATIONS_3D Vectorized 3D softened Newtonian accelerations.
%
%   a_i = -G * sum_{j ~= i} m_j * (r_i - r_j) / (|r_i - r_j|^2 + eps^2)^(3/2)
%
%   Inputs:
%     pos       - N x 3 array of Cartesian coordinates
%     masses    - N x 1 column vector of body masses
%     G         - Gravitational constant (scalar)
%     softening - Plummer softening length eps (scalar)
%
%   Output:
%     acc       - N x 3 array of gravitational accelerations

    narginchk(4, 4);

    validateattributes(pos, {'numeric'}, {'2d', 'ncols', 3, 'finite', 'real'});
    validateattributes(masses, {'numeric'}, {'vector', 'finite', 'real'});
    validateattributes(G, {'numeric'}, {'scalar', 'finite', 'real'});
    validateattributes(softening, {'numeric'}, {'scalar', 'nonnegative', 'finite', 'real'});

    masses = masses(:);
    if size(pos, 1) ~= numel(masses)
        error('compute_accelerations_3d:SizeMismatch', ...
            'pos must have the same number of rows as masses has elements.');
    end

    x = pos(:, 1);
    y = pos(:, 2);
    z = pos(:, 3);

    dx = x - x.';
    dy = y - y.';
    dz = z - z.';

    dist_sq = dx.^2 + dy.^2 + dz.^2 + softening^2;
    inv_dist3 = dist_sq.^(-1.5);
    inv_dist3(1:size(pos, 1)+1:end) = 0.0;

    w = -G .* (inv_dist3 .* masses.');

    acc = [sum(w .* dx, 2), sum(w .* dy, 2), sum(w .* dz, 2)];
end
