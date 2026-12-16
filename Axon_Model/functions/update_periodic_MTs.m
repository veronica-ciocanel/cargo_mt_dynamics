function [MTs_new, angles_new, mt_connection, true_ends, mt_parent, s_new] = ...
    update_periodic_MTs(MTs, angles, period, x_new, s_new, previous_parent)
%UPDATE_PERIODIC_MTS Refresh periodic MT geometry and remap attached cargo.

[MTs_new, angles_new, mt_connection, true_ends, mt_parent] = ...
    adjust_MTs_period(MTs, angles, period);

for cargo_index = find(s_new ~= 0)'
    old_segment = s_new(cargo_index);
    if ~isfinite(old_segment) || old_segment ~= fix(old_segment) || ...
            old_segment < 1 || old_segment > numel(previous_parent)
        s_new(cargo_index) = 0;
        continue
    end

    candidates = find(mt_parent == previous_parent(old_segment));
    if isempty(candidates)
        s_new(cargo_index) = 0;
        continue
    end

    cargo_pos = x_new(cargo_index, :);
    candidate_distance = inf(numel(candidates), 1);
    for candidate_index = 1:numel(candidates)
        segment = MTs_new(candidates(candidate_index), :);
        start_pos = segment(1:2);
        segment_vec = segment(3:4) - start_pos;
        segment_length_sq = sum(segment_vec.^2);

        for x_shift = [-period, 0, period]
            point = cargo_pos + [x_shift, 0];
            if segment_length_sq == 0
                fraction = 0;
            else
                fraction = dot(point - start_pos, segment_vec) / segment_length_sq;
                fraction = min(max(fraction, 0), 1);
            end
            distance = norm(point - (start_pos + fraction * segment_vec));
            candidate_distance(candidate_index) = min( ...
                candidate_distance(candidate_index), distance);
        end
    end

    [~, nearest_candidate] = min(candidate_distance);
    s_new(cargo_index) = candidates(nearest_candidate);
end
end
