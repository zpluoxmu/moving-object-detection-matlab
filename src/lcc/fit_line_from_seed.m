function [parameters, fitInfo, support2D, support3D] = fit_line_from_seed( ...
    points, projection, seed, neighborCount, distanceThreshold)
%FIT_LINE_FROM_SEED Fit a line starting from the three points nearest the seed.
%   Each step considers the closest candidate to the last accepted point.
%   The fit uses centered and scaled least squares. A seed with no usable
%   spread in projected X has empty supports and an infinite residual norm.

    if size(projection, 1) < 3
        [parameters, fitInfo, support2D, support3D] = empty_fit(points);
        return;
    end

    seedRows = knnsearch(projection, seed, 'K', 3);
    projectedSeeds = projection(seedRows, :);
    [parameters, residualNorm, fitCenter] = fit_projected_support(projectedSeeds);
    if ~isfinite(residualNorm)
        [parameters, fitInfo, support2D, support3D] = empty_fit(points);
        return;
    end
    supportCount = numel(seedRows);
    capacity = min(size(projection, 1), supportCount + max(0, floor(neighborCount)));
    support2D = zeros(capacity, size(projection, 2), 'like', projection);
    support3D = zeros(capacity, size(points, 2), 'like', points);
    support2D(1:supportCount, :) = projectedSeeds;
    support3D(1:supportCount, :) = points(seedRows, :);
    candidates2D = projection;
    candidates3D = points;
    candidates2D(seedRows, :) = [];
    candidates3D(seedRows, :) = [];

    % A candidate position comes from the shrinking 2-D pool and also
    % indexes the fixed 3-D pool, so their selected rows may differ.
    for attempt = 1:neighborCount
        if isempty(candidates2D)
            break;
        end
        lastPoint = support2D(supportCount, :);
        neighbor = knnsearch(candidates2D, lastPoint);
        nextPoint = candidates2D(neighbor, :);
        slope = parameters(1);
        distance = abs(slope * (nextPoint(1) - fitCenter(1)) - (nextPoint(2) - fitCenter(2)));
        if slope ~= 0
            distance = distance / abs(slope);
        end
        if distance < distanceThreshold
            supportCount = supportCount + 1;
            support2D(supportCount, :) = nextPoint;
            support3D(supportCount, :) = candidates3D(neighbor, :);
            [parameters, residualNorm, fitCenter] = fit_projected_support(support2D(1:supportCount, :));
        end
        candidates2D(neighbor, :) = [];
    end
    support2D = support2D(1:supportCount, :);
    support3D = support3D(1:supportCount, :);
    fitInfo = struct('normr', residualNorm);
end

function [parameters, residualNorm, center] = fit_projected_support(support)
    x = double(support(:, 1));
    y = double(support(:, 2));
    xOffset = x - x(1);
    xScale = max(abs(xOffset));
    if xScale <= eps(max(abs(x)))
        parameters = [0, 0];
        residualNorm = Inf;
        center = [NaN, NaN];
        return;
    end
    scaledX = xOffset ./ xScale;
    meanScaledX = mean(scaledX);
    centeredX = scaledX - meanScaledX;
    center = [x(1) + meanScaledX * xScale, mean(y)];
    centeredY = y - center(2);
    slopeScaled = (centeredX.' * centeredY) / (centeredX.' * centeredX);
    slope = slopeScaled / xScale;
    parameters = [slope, center(2) - slope * center(1)];
    residualNorm = norm(centeredY - slopeScaled * centeredX);
    if ~all(isfinite(parameters))
        residualNorm = Inf;
    end
end

function [parameters, fitInfo, support2D, support3D] = empty_fit(points)
    parameters = [0, 0];
    fitInfo = struct('normr', Inf);
    support2D = zeros(0, 2, 'like', points);
    support3D = zeros(0, size(points, 2), 'like', points);
end
