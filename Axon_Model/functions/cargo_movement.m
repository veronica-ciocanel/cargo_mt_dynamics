function [x_new, s_new] = cargo_movement(mode, x_new, s_new, y_pos, ...
    plus_cargo, num_mt, critical_distance, K, dt, Dc, V, ...
    domain_width, domain_height, varargin)
%CARGO_MOVEMENT Advance cargo locations and transport states by one step.
% Healthy mode takes mt_connection and true_ends. Proximal/distal modes
% take loc_right_boundary and retain reflective x-boundaries.

if strcmpi(mode, 'healthy')
    periodic = true;
    if numel(varargin) ~= 2
        error('cargo_movement:InvalidInputs', ...
            'Healthy mode requires mt_connection and true_ends.');
    end
    mt_connection = varargin{1};
    true_ends = varargin{2};
elseif strcmpi(mode, 'proximal') || strcmpi(mode, 'distal')
    periodic = false;
    if numel(varargin) ~= 1
        error('cargo_movement:InvalidInputs', ...
            'Proximal and distal modes require loc_right_boundary.');
    end
    loc_right_boundary = varargin{1};
else
    error('cargo_movement:InvalidMode', ...
        'mode must be ''healthy'', ''proximal'', or ''distal''.');
end

num_particles = size(x_new, 1);
eff_num_mt = size(y_pos, 2);
s_old = s_new;
x_old = x_new;

if periodic
    if size(mt_connection, 1) ~= eff_num_mt || size(mt_connection, 2) ~= 2 || ...
            ~isstruct(true_ends) || ~isfield(true_ends, 'minusEnd') || ...
            ~isfield(true_ends, 'plusEnd') || ...
            numel(true_ends.minusEnd) ~= eff_num_mt || ...
            numel(true_ends.plusEnd) ~= eff_num_mt
        error('cargo_movement:InvalidGeometry', ...
            'Healthy geometry must provide two endpoint links and true-end flags per segment.');
    end
elseif eff_num_mt ~= num_mt
    error('cargo_movement:InvalidGeometry', ...
        'Non-periodic y_pos must contain one column per MT.');
end

%% Diffusion to transport: bind to the closest segment.
if eff_num_mt == 0
    s_new(:) = 0;
else
    search_y_pos = y_pos;
    segment_lookup = (1:eff_num_mt)';
    if periodic
        for shift = [-domain_width, domain_width]
            shifted = y_pos;
            shifted([1, 3], :) = shifted([1, 3], :) + shift;
            search_y_pos = [search_y_pos, shifted]; %#ok<AGROW>
            segment_lookup = [segment_lookup; (1:eff_num_mt)']; %#ok<AGROW>
        end
    end

    search_count = size(search_y_pos, 2);
    line_vec = reshape(search_y_pos(1:2, :) - search_y_pos(3:4, :), ...
        1, 2, search_count);
    line_mat = repmat(line_vec, num_particles, 1, 1);
    line_len_mat = sqrt(sum(line_mat.^2, 2));
    line_len_mat(line_len_mat == 0) = 1;
    line_unit_mat = line_mat ./ line_len_mat;

    repeated_x_loc = repmat(reshape(x_old, num_particles, 2, 1), ...
        1, 1, search_count);
    repeated_y_pos = repmat(reshape(search_y_pos(3:4, :), ...
        1, 2, search_count), num_particles, 1, 1);
    pnt_mat = repeated_x_loc - repeated_y_pos;
    pnt_mat_scaled = pnt_mat ./ line_len_mat;
    t_dist = sum(line_unit_mat .* pnt_mat_scaled, 2);
    t_dist = min(max(t_dist, 0), 1);
    nearest = line_mat .* t_dist;
    distance = sqrt(sum((nearest - pnt_mat).^2, 2));
    [closest_distance, closest_search] = min(distance, [], 3);
    closest_distance = reshape(closest_distance, num_particles, 1);
    closest_MT = segment_lookup(reshape(closest_search, num_particles, 1));

    bind = closest_distance < critical_distance & s_old == 0;
    s_new(bind) = closest_MT(bind);
end

%% Transport to diffusion: stochastic detachment and true MT ends.
chi_i = rand(num_particles, 1);
trans_to_diff = chi_i < K * dt & s_old ~= 0;
s_new(trans_to_diff) = 0;

if periodic
    for is_plus = [true, false]
        if is_plus
            trans_index = find(s_old ~= 0 & plus_cargo);
            end_flags = true_ends.plusEnd(:);
            end_rows = 3:4;
        else
            trans_index = find(s_old ~= 0 & ~plus_cargo);
            end_flags = true_ends.minusEnd(:);
            end_rows = 1:2;
        end
        if isempty(trans_index)
            continue
        end

        trans_MTs = s_old(trans_index);
        valid = trans_MTs >= 1 & trans_MTs <= eff_num_mt;
        detach = ~valid;
        if any(valid)
            end_flags_for_cargo = end_flags(trans_MTs(valid));
            y_end = y_pos(end_rows, trans_MTs(valid));
            cargo_pos = x_old(trans_index(valid), :)';
            end_delta = y_end - cargo_pos;
            end_delta(1, :) = mod(end_delta(1, :) + domain_width / 2, ...
                domain_width) - domain_width / 2;
            at_end = vecnorm(end_delta, 2, 1)' <= critical_distance;
            detach(valid) = end_flags_for_cargo & at_end;
        end
        s_new(trans_index(detach)) = 0;
    end
else
    if strcmpi(mode, 'distal')
        s_new(x_new(:, 1) < 0.1) = 0;
    else
        s_new(x_new(:, 1) > domain_width - 0.1) = 0;
    end

    valid = s_old ~= 0 & s_old >= 1 & s_old <= eff_num_mt;
    s_new(s_old ~= 0 & ~valid) = 0;
    for is_plus = [true, false]
        if is_plus
            cargo_index = find(valid & plus_cargo);
            end_rows = 3:4;
        else
            cargo_index = find(valid & ~plus_cargo);
            end_rows = 1:2;
        end
        if isempty(cargo_index)
            continue
        end
        mt_index = s_old(cargo_index);
        end_pos = y_pos(end_rows, mt_index);
        at_end = vecnorm(end_pos - x_old(cargo_index, :)', 2, 1)' ...
            <= critical_distance;
        s_new(cargo_index(at_end)) = 0;
    end
end

%% Move diffusing and transported cargo.
diff_index = find(s_new == 0);
if ~isempty(diff_index)
    xi_i = normrnd(0, 1, [numel(diff_index), 2]);
    x_new(diff_index, :) = x_new(diff_index, :) + sqrt(2 * Dc * dt) * xi_i;
end

for is_plus = [true, false]
    if is_plus
        trans_index = find(s_new ~= 0 & plus_cargo);
        end_rows = 3:4;
    else
        trans_index = find(s_new ~= 0 & ~plus_cargo);
        end_rows = 1:2;
    end
    if isempty(trans_index)
        continue
    end
    trans_MTs = s_new(trans_index);
    valid = trans_MTs >= 1 & trans_MTs <= eff_num_mt;
    s_new(trans_index(~valid)) = 0;
    trans_index = trans_index(valid);
    trans_MTs = trans_MTs(valid);
    if isempty(trans_index)
        continue
    end
    end_pos = y_pos(end_rows, trans_MTs)';
    direction = end_pos - x_old(trans_index, :);
    if periodic
        direction(:, 1) = mod(direction(:, 1) + domain_width / 2, ...
            domain_width) - domain_width / 2;
    end
    direction_length = sqrt(sum(direction.^2, 2));
    direction_length(direction_length == 0) = 1;
    x_new(trans_index, :) = x_new(trans_index, :) + ...
        V * dt * direction ./ direction_length;
end

if periodic
    upper = x_new(:, 2) > domain_height;
    lower = x_new(:, 2) < 0;
    x_new(upper, 2) = 2 * domain_height - x_new(upper, 2);
    x_new(lower, 2) = -x_new(lower, 2);

    crossed_right = x_new(:, 1) >= domain_width & x_old(:, 1) < domain_width;
    crossed_left = x_new(:, 1) <= 0 & x_old(:, 1) > 0;
    crossed_left = crossed_left | x_new(:, 1) < 0;
    crossed = find(crossed_right | crossed_left);
    for i = 1:numel(crossed)
        cargo = crossed(i);
        mt = s_new(cargo);
        if mt == 0
            continue
        end
        if plus_cargo(cargo)
            neighbor_column = 2;
        else
            neighbor_column = 1;
        end
        if mt >= 1 && mt <= eff_num_mt
            neighbor = mt_connection(mt, neighbor_column);
            if neighbor ~= 0
                s_new(cargo) = neighbor;
            end
        end
    end
    x_new(:, 1) = mod(x_new(:, 1), domain_width);
else
    if strcmpi(mode, 'distal')
        left = x_new(:, 1) < 0;
        x_new(left, 1) = abs(x_new(left, 1));
    else
        right = x_new(:, 1) > loc_right_boundary;
        x_new(right, 1) = 2 * loc_right_boundary - x_new(right, 1);
    end
    upper = x_new(:, 2) > domain_height;
    lower = x_new(:, 2) < 0;
    x_new(upper, 2) = 2 * domain_height - x_new(upper, 2);
    x_new(lower, 2) = -x_new(lower, 2);
end
end
