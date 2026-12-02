function [voxelPointIds, pointCounts, movingVoxels, objectIds] = ...
    voxelize_labeled_point_cloud(points, voxelSize, movingLabels, instanceLabels)
%VOXELIZE_LABELED_POINT_CLOUD Assign labeled XYZ points to a voxel grid.
%   POINTS is N-by-3. MOVINGLABELS (0 or 1) and INSTANCELABELS (0 for
%   static points) are aligned with its rows. VOXELPOINTIDS stores the
%   one-based input row indices in each voxel. POINTCOUNTS, MOVINGVOXELS,
%   and OBJECTIDS have the same grid dimensions.
%
%   Along each axis, subtract the minimum coordinate, divide by VOXELSIZE,
%   round up with CEIL, and clamp the result to at least 1.
%   A voxel is moving if strictly more than half its points are labeled
%   moving. Its object ID is the rounded sum of instance labels divided by
%   the number of moving points. Other voxels have object ID zero.

    validateattributes(voxelSize, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'positive'}, mfilename, 'voxelSize');
    pointCount = size(points, 1);
    if size(points, 2) ~= 3 || numel(movingLabels) ~= pointCount || ...
            numel(instanceLabels) ~= pointCount
        error('PointCloudDetection:InvalidVoxelInput', ...
            'Provide N-by-3 points and one moving label and instance label per point.');
    end
    if pointCount == 0
        voxelPointIds = cell(0, 0, 0);
        pointCounts = zeros(0, 0, 0);
        movingVoxels = zeros(0, 0, 0);
        objectIds = zeros(0, 0, 0);
        return;
    end

    origin = min(points, [], 1);
    gridSize = max(1, ceil((max(points, [], 1) - origin) ./ voxelSize));
    pointSubscripts = max(1, ceil((points - origin) ./ voxelSize));
    voxelPointIds = cell(gridSize);
    pointCounts = zeros(gridSize);
    movingCounts = zeros(gridSize);
    instanceSums = zeros(gridSize);

    for pointId = 1:pointCount
        x = pointSubscripts(pointId, 1);
        y = pointSubscripts(pointId, 2);
        z = pointSubscripts(pointId, 3);
        voxelPointIds{x, y, z}(end + 1) = pointId;
        pointCounts(x, y, z) = pointCounts(x, y, z) + 1;
        movingCounts(x, y, z) = movingCounts(x, y, z) + movingLabels(pointId);
        instanceSums(x, y, z) = instanceSums(x, y, z) + instanceLabels(pointId);
    end

    movingVoxels = zeros(gridSize);
    objectIds = zeros(gridSize);
    occupied = find(pointCounts > 0);
    moving = occupied(movingCounts(occupied) ./ pointCounts(occupied) > 0.5);
    movingVoxels(moving) = 1;
    objectIds(moving) = round(instanceSums(moving) ./ movingCounts(moving));
end
