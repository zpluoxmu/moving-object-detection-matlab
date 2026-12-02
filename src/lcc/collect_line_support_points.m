function points = collect_line_support_points(lineSupports)
%COLLECT_LINE_SUPPORT_POINTS Combine XYZ rows from line support sets.
%   Row unions remove duplicates when additional supports are present.
%   An absent or empty first support produces an empty N-by-3 result.

    if isempty(lineSupports) || isempty(lineSupports{1})
        points = zeros(0, 3);
        return;
    end
    points = lineSupports{1}(:, 1:3);
    for lineId = 2:numel(lineSupports)
        nextSupport = lineSupports{lineId};
        if isempty(nextSupport)
            nextSupport = zeros(0, 3);
        end
        points = union(points, nextSupport(:, 1:3), 'rows');
    end
end
