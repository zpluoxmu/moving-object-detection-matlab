function [slopeVariance, interceptVariance, selectedParameters, ...
    selectedSupports2D, selectedSupports3D] = merge_and_score_lines( ...
    lineParameters, supports2D, supports3D, mergeThreshold)
%MERGE_AND_SCORE_LINES Merge near lines twice and score up to seven supports.
%   Merging uses distance in the slope-intercept plane. For each selected
%   coefficient vector C, compute the variance of (C - min(C)) / max(C).

    for pass = 1:2
        [lineParameters, supports2D, supports3D] = merge_once( ...
            lineParameters, supports2D, supports3D, mergeThreshold);
    end
    supportSizes = cellfun(@(support) size(support, 1), supports2D);
    [~, order] = sort(supportSizes);
    if isempty(order)
        slopeVariance = Inf;
        interceptVariance = Inf;
        selectedParameters = zeros(0, 3);
        selectedSupports2D = cell(0, 1);
        selectedSupports3D = cell(0, 1);
        return;
    end
    selected = order(end:-1:max(1, numel(order) - 6));
    selectedParameters = lineParameters(selected, :);
    selectedSupports2D = reshape(supports2D(selected), [], 1);
    selectedSupports3D = reshape(supports3D(selected), [], 1);
    slopeVariance = normalized_coefficient_variance(selectedParameters(:, 1));
    interceptVariance = normalized_coefficient_variance(selectedParameters(:, 2));
end

function [parameters, merged2D, merged3D] = merge_once(parameters, supports2D, ...
    supports3D, mergeThreshold)
    [pairs, nextPair] = find_line_merge_pairs(parameters, mergeThreshold);
    merged2D = supports2D;
    merged3D = supports3D;
    if nextPair == 1
        return;
    end
    for pair = 1:size(pairs, 1)
        keepId = pairs(pair, 1);
        mergeId = pairs(pair, 2);
        merged2D{keepId} = union(supports2D{keepId}, supports2D{mergeId}, 'rows');
        merged3D{keepId} = union(supports3D{keepId}, supports3D{mergeId}, 'rows');
    end
    dropIds = pairs(:, 2);
    parameters(dropIds, :) = [];
    merged2D(dropIds) = [];
    merged3D(dropIds) = [];
end

function value = normalized_coefficient_variance(coefficients)
    normalized = (coefficients - min(coefficients)) ./ max(coefficients);
    value = var(normalized);
end
