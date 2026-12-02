function retainedVoxels = filter_candidate_voxels(points, voxelPointIds, pointCounts, ...
    minPointCount, maxPointCount, voxelSize, xSize, ySize, zSize)
%FILTER_CANDIDATE_VOXELS Select voxels by point count and spatial geometry.
%   Point count bounds are inclusive. The spatial filters use the extent
%   of the point set, grid boundaries, local subvoxel occupancy, and PCA
%   shape variance. Each output row contains a point matrix in column one
%   and the corresponding one-based [ix, iy, iz] subscript in column two.

    candidateIds = find(pointCounts >= minPointCount & pointCounts <= maxPointCount);
    [gridX, gridY, gridZ] = ind2sub([xSize, ySize, zSize], candidateIds);
    retainedVoxels = cell(numel(candidateIds), 2);
    retainedCount = 0;
    minVolume = voxelSize * voxelSize * voxelSize * 0.3;
    minArea = voxelSize * voxelSize * 0.3;
    subvoxelSize = voxelSize * 0.2;

    % Apply the Z extent check only if all count-qualified voxels are below
    % the grid midplane.
    allCandidatesBelowMidplane = all(gridZ < zSize / 2);
    for candidate = 1:numel(candidateIds)
        ids = voxelPointIds{candidateIds(candidate)};
        if isempty(ids)
            continue;
        end
        voxelPoints = points(ids, :);
        extents = max(voxelPoints, [], 1) - min(voxelPoints, [], 1);
        dx = extents(1);
        dy = extents(2);
        dz = extents(3);
        if ~(dx * dy * dz > minVolume && dx * dy > minArea && ...
                dx * dz > minArea && dz * dy > minArea)
            continue;
        end
        subscript = [gridX(candidate), gridY(candidate), gridZ(candidate)];
        if any(subscript <= 1) || any(subscript >= [xSize, ySize, zSize])
            continue;
        end
        if dz < voxelSize / 3 && allCandidatesBelowMidplane
            continue;
        end
        if compute_subvoxel_occupancy(voxelPoints, subvoxelSize, 1) < 0.4
            continue;
        end
        if compute_pca_shape_features(voxelPoints) > 0.06
            continue;
        end
        retainedCount = retainedCount + 1;
        retainedVoxels(retainedCount, :) = {voxelPoints, subscript};
    end
    retainedVoxels = retainedVoxels(1:retainedCount, :);
end
