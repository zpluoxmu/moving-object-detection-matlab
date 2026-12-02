function refinedPoints = extract_bounding_box_points(rawPoints, growthPoints, fallbackWhenEmpty)
%EXTRACT_BOUNDING_BOX_POINTS Select scene rows within the closed growth XYZ bounds.
%   Points on any face, edge, or corner of the box are included. When
%   FALLBACKWHENEMPTY is true and no scene rows lie within the bounds,
%   return GROWTHPOINTS with its column layout.

    if isempty(growthPoints)
        refinedPoints = rawPoints([], :);
        return;
    end

    lower = min(growthPoints(:, 1:3), [], 1);
    upper = max(growthPoints(:, 1:3), [], 1);
    xyz = rawPoints(:, 1:3);
    inside = all(xyz >= lower & xyz <= upper, 2);
    refinedPoints = rawPoints(inside, :);
    if isempty(refinedPoints) && fallbackWhenEmpty
        refinedPoints = growthPoints;
    end
end
