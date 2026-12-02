function [lastViewParameters, score, bestViewParameters, bestSupports2D, ...
    bestSupports3D, bestDirection] = score_voxel_three_views( ...
    points, sampleRate, neighborCount, distanceThreshold, mergeThreshold)
%SCORE_VOXEL_THREE_VIEWS Score the YZ, XZ, and XY projections of a voxel.
%   SCORE is the selected sum of slope and intercept variances. The first
%   output retains the unmerged parameters from the last view, XY. The
%   remaining parameter and support outputs refer to the selected view.
%   A tie for the minimum involving YZ selects YZ. When only XZ and XY
%   tie for the minimum, the returned score is Inf and BESTDIRECTION is 1.

    axesKept = [2, 3; 1, 3; 1, 2];
    viewScores = zeros(3, 1);
    viewParameters = cell(3, 1);
    viewSupports2D = cell(3, 1);
    viewSupports3D = cell(3, 1);
    for viewId = 1:3
        projection = points(:, axesKept(viewId, :));
        [lastViewParameters, supports2D, supports3D] = fit_projected_lines( ...
            points, projection, sampleRate, neighborCount, distanceThreshold);
        [slopeVariance, interceptVariance, viewParameters{viewId}, ...
            viewSupports2D{viewId}, viewSupports3D{viewId}] = merge_and_score_lines( ...
            lastViewParameters, supports2D, supports3D, mergeThreshold);
        viewScores(viewId) = slopeVariance + interceptVariance;
    end

    if viewScores(1) <= viewScores(2) && viewScores(1) <= viewScores(3)
        bestDirection = 1;
    elseif viewScores(2) < viewScores(1) && viewScores(2) < viewScores(3)
        bestDirection = 2;
    elseif viewScores(3) < viewScores(1) && viewScores(3) < viewScores(2)
        bestDirection = 3;
    else
        score = Inf;
        bestViewParameters = zeros(0, 3);
        bestSupports2D = cell(0, 1);
        bestSupports3D = viewSupports3D{1};
        bestDirection = 1;
        return;
    end

    score = viewScores(bestDirection);
    bestViewParameters = viewParameters{bestDirection};
    bestSupports2D = viewSupports2D{bestDirection};
    bestSupports3D = viewSupports3D{bestDirection};
end
