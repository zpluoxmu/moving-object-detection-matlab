function [lineParameters, supports2D, supports3D] = fit_projected_lines( ...
    points, projection, sampleRate, neighborCount, distanceThreshold)
%FIT_PROJECTED_LINES Fit one candidate line per randomly selected sample.
%   POINTS and PROJECTION contain corresponding rows. LINEPARAMETERS
%   contains slope, intercept, and residual norm. SUPPORTS2D and
%   SUPPORTS3D contain the corresponding support sets for each sample.
%   Samples without a finite slope-intercept fit are omitted. This
%   function uses the caller's MATLAB random number stream.

    pointCount = size(projection, 1);
    if pointCount < 3
        lineParameters = zeros(0, 3);
        supports2D = cell(0, 1);
        supports3D = cell(0, 1);
        return;
    end

    sampleCount = ceil(sampleRate * pointCount);
    order = randperm(pointCount);
    selectedRows = order(1:sampleCount);
    lineParameters = zeros(sampleCount, 3);
    supports2D = cell(sampleCount, 1);
    supports3D = cell(sampleCount, 1);
    validFits = false(sampleCount, 1);
    for sampleId = 1:sampleCount
        seed = projection(selectedRows(sampleId), :);
        [parameters, fitInfo, supports2D{sampleId}, supports3D{sampleId}] = ...
            fit_line_from_seed(points, projection, seed, neighborCount, distanceThreshold);
        validFits(sampleId) = isfinite(fitInfo.normr);
        lineParameters(sampleId, :) = [parameters, fitInfo.normr];
    end
    lineParameters = lineParameters(validFits, :);
    supports2D = supports2D(validFits);
    supports3D = supports3D(validFits);
end
