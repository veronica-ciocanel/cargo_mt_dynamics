function [MTs_new, angles_new, mt_connection, true_ends, mt_parent] = ...
    adjust_MTs_period(MTs, angles, period)
%ADJUST_MTS_PERIOD Split MTs at periodic x-boundaries.
% MT rows retain their minus-to-plus orientation. mt_connection(:,1) and
% mt_connection(:,2) identify the neighboring segment at each respective
% endpoint; zero indicates no connected segment. true_ends marks physical
% minus and plus ends, not the artificial ends created by splitting.

if size(MTs, 2) ~= 4 || numel(angles) ~= size(MTs, 1)
    error('adjust_MTs_period:InvalidInputs', ...
        'MTs must have four columns and one angle per row.');
end
if ~isscalar(period) || ~isfinite(period) || period <= 0
    error('adjust_MTs_period:InvalidPeriod', ...
        'period must be a positive finite scalar.');
end

angles = angles(:);
MTs_new = zeros(0, 4);
angles_new = zeros(0, 1);
mt_parent = zeros(0, 1);
minus_end = false(0, 1);
plus_end = false(0, 1);
tol = 1e-10 * max(1, period);

for k = 1:size(MTs, 1)
    x1 = MTs(k, 1);
    y1 = MTs(k, 2);
    x2 = MTs(k, 3);
    y2 = MTs(k, 4);
    dx = x2 - x1;

    if dx == 0
        x_wrapped = mod(x1, period);
        fragments = [x_wrapped, y1, x_wrapped, y2];
    else
        low_boundary = floor(min(x1, x2) / period) + 1;
        high_boundary = ceil(max(x1, x2) / period) - 1;
        if low_boundary <= high_boundary
            boundaries = (low_boundary:high_boundary)' * period;
            t_boundaries = (boundaries - x1) / dx;
            t_boundaries = t_boundaries(t_boundaries > 0 & t_boundaries < 1);
        else
            t_boundaries = zeros(0, 1);
        end

        t_points = [0; sort(t_boundaries); 1];
        fragments = zeros(numel(t_points) - 1, 4);
        for j = 1:numel(t_points)-1
            t1 = t_points(j);
            t2 = t_points(j + 1);
            cell_index = floor((x1 + ((t1 + t2) / 2) * dx) / period);
            xa = x1 + t1 * dx - cell_index * period;
            xb = x1 + t2 * dx - cell_index * period;
            ya = y1 + t1 * (y2 - y1);
            yb = y1 + t2 * (y2 - y1);

            if abs(xa) < tol
                xa = 0;
            elseif abs(xa - period) < tol
                xa = period;
            end
            if abs(xb) < tol
                xb = 0;
            elseif abs(xb - period) < tol
                xb = period;
            end
            fragments(j, :) = [xa, ya, xb, yb];
        end
    end

    fragment_count = size(fragments, 1);
    MTs_new = [MTs_new; fragments]; %#ok<AGROW>
    angles_new = [angles_new; repmat(angles(k), fragment_count, 1)]; %#ok<AGROW>
    mt_parent = [mt_parent; repmat(k, fragment_count, 1)]; %#ok<AGROW>
    minus_end = [minus_end; true; false(fragment_count - 1, 1)]; %#ok<AGROW>
    plus_end = [plus_end; false(fragment_count - 1, 1); true]; %#ok<AGROW>
end

mt_connection = zeros(size(MTs_new, 1), 2);
for k = 1:size(MTs, 1)
    fragments = find(mt_parent == k);
    for j = 1:numel(fragments)-1
        mt_connection(fragments(j), 2) = fragments(j + 1);
        mt_connection(fragments(j + 1), 1) = fragments(j);
    end
end

true_ends = struct('minusEnd', minus_end, 'plusEnd', plus_end);
end
