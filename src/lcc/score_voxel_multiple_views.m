function [lineParameters, score, bestViewParameters, bestSupports2D, ...
    bestSupports3D, bestDirection, viewScores] = score_voxel_multiple_views( ...
    points, sampleRate, neighborCount, distanceThreshold, mergeThreshold, directionCount)
%SCORE_VOXEL_MULTIPLE_VIEWS Score voxel projections across axial and diagonal views.
%   DIRECTIONCOUNT selects 3, 5, 7, 9, or 13 views. The first three are
%   YZ, XZ, and XY. Additional views use face and body diagonal normals.
%   Other direction counts use the three axial views.
%   The two parameter outputs both contain the selected view's merged lines.

    directions = projection_directions(directionCount);
    viewCount = size(directions, 1);
    viewScores = zeros(viewCount, 1);
    viewParameters = cell(viewCount, 1);
    viewSupports2D = cell(viewCount, 1);
    viewSupports3D = cell(viewCount, 1);
    for viewId = 1:viewCount
        projection = project_to_plane(points, directions(viewId, :));
        [parameters, supports2D, supports3D] = fit_projected_lines( ...
            points, projection, sampleRate, neighborCount, distanceThreshold);
        [slopeVariance, interceptVariance, viewParameters{viewId}, ...
            viewSupports2D{viewId}, viewSupports3D{viewId}] = ...
            merge_and_score_lines(parameters, supports2D, supports3D, mergeThreshold);
        viewScores(viewId) = slopeVariance + interceptVariance;
    end
    [score, bestDirection] = min(viewScores);
    bestViewParameters = viewParameters{bestDirection};
    bestSupports2D = viewSupports2D{bestDirection};
    bestSupports3D = viewSupports3D{bestDirection};
    lineParameters = bestViewParameters;
end

function directions = projection_directions(directionCount)
    axial = eye(3);
    face = [1, 1, 0; 1, -1, 0; 1, 0, 1; 1, 0, -1; 0, 1, 1; 0, 1, -1];
    face = face ./ vecnorm(face, 2, 2);
    body = [1, 1, 1; 1, 1, -1; 1, -1, 1; -1, 1, 1];
    body = body ./ vecnorm(body, 2, 2);
    switch directionCount
        case 5
            directions = [axial; face(1:2, :)];
        case 7
            directions = [axial; face(1:4, :)];
        case 9
            directions = [axial; face];
        case 13
            directions = [axial; face; body];
        otherwise
            directions = axial;
    end
end

function projection = project_to_plane(points, direction)
    if isequal(direction, [1, 0, 0])
        projection = points(:, [2, 3]);
    elseif isequal(direction, [0, 1, 0])
        projection = points(:, [1, 3]);
    elseif isequal(direction, [0, 0, 1])
        projection = points(:, [1, 2]);
    else
        % Use Gram-Schmidt to obtain an orthonormal basis for the plane.
        if abs(direction(3)) < 0.9
            reference = [0, 0, 1];
        else
            reference = [1, 0, 0];
        end
        u = reference - dot(reference, direction) * direction;
        u = u / norm(u);
        v = cross(direction, u);
        projection = [points * u', points * v'];
    end
end
