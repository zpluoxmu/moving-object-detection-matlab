function [regionSubscripts, acceptedDirections] = grow_voxel_region( ...
    ~, seed, pointCounts, xSize, ySize, zSize, ~, seedDirection, points, ...
    voxelPointIds, sampleRate, neighborCount, distanceThreshold, mergeThreshold, ...
    scoreThreshold, cachedSubscripts, cachedScores, cachedDirections)
%GROW_VOXEL_REGION Grow a DTV region from one seed voxel.
%   SEED and CACHEDSUBSCRIPTS use one-based [x, y, z] grid coordinates.
%   REGIONSUBSCRIPTS is in grid linear index order. ACCEPTEDDIRECTIONS
%   follows admission order and excludes the seed. The first and seventh
%   positional inputs are placeholders for the region number and seed score.

    gridSize = [xSize, ySize, zSize];
    if isempty(seed)
        regionSubscripts = zeros(0, 3);
        acceptedDirections = [];
        return;
    end
    neighborOffsets = [0, 0, 1; 0, 0, -1; 1, 0, 0; -1, 0, 0; 0, 1, 0; 0, -1, 0];
    minRegularPoints = 20;
    maxRegularPoints = 1000;
    minSparsePoints = 2;
    maxSparsePoints = 50;
    sparseAdmissionSize = 20;
    volumeCheckSize = 100;
    maxVolumeChange = 0.1;
    maxShapeVariance = 0.698;

    seedId = sub2ind(gridSize, seed(1), seed(2), seed(3));
    region = false(gridSize);
    region(seedId) = true;
    frontier = region;
    seedPoints = points(voxelPointIds{seedId}, :);
    minBounds = min(seedPoints, [], 1);
    maxBounds = max(seedPoints, [], 1);
    lastDirection = seedDirection;
    acceptedDirections = [];

    while any(frontier(:))
        frontierIds = find(frontier);
        [x, y, z] = ind2sub(gridSize, frontierIds);
        regionSize = nnz(region);
        for frontierIndex = 1:numel(frontierIds)
            frontier(frontierIds(frontierIndex)) = false;
            current = [x(frontierIndex), y(frontierIndex), z(frontierIndex)];
            for neighborIndex = 1:size(neighborOffsets, 1)
                neighbor = current + neighborOffsets(neighborIndex, :);
                % Neighbor indices must stay below the last index on each axis.
                if any(neighbor < 1) || any(neighbor >= gridSize)
                    continue;
                end
                voxelId = sub2ind(gridSize, neighbor(1), neighbor(2), neighbor(3));
                if region(voxelId)
                    continue;
                end

                count = pointCounts(voxelId);
                admitSparse = regionSize > sparseAdmissionSize && ...
                    count > minSparsePoints && count < maxSparsePoints;
                if ~admitSparse
                    if count <= minRegularPoints || count >= maxRegularPoints
                        continue;
                    end
                    candidates = points(voxelPointIds{voxelId}, :);

                    % Update the bounding volume before checking the remaining
                    % criteria, so even rejected neighbors affect later checks.
                    previousVolume = bounding_volume(minBounds, maxBounds);
                    minBounds = min(minBounds, min(candidates, [], 1));
                    maxBounds = max(maxBounds, max(candidates, [], 1));
                    nextVolume = bounding_volume(minBounds, maxBounds);
                    volumeChange = abs(nextVolume - previousVolume) / previousVolume;
                    if regionSize > volumeCheckSize && volumeChange > maxVolumeChange
                        continue;
                    end
                    if compute_pca_shape_features(candidates) > maxShapeVariance
                        continue;
                    end

                    [hasCachedScore, cacheIndex] = ismember(neighbor, cachedSubscripts, 'rows');
                    if hasCachedScore
                        score = cachedScores(cacheIndex);
                        lastDirection = cachedDirections(cacheIndex);
                    else
                        [~, score, ~, ~, ~, lastDirection] = score_voxel_three_views( ...
                            candidates, sampleRate, neighborCount, distanceThreshold, mergeThreshold);
                    end
                    if ~(score < scoreThreshold)
                        continue;
                    end
                end

                region(voxelId) = true;
                frontier(voxelId) = true;
                % Sparse admission reuses the last measured direction.
                % If no score was measured yet, use the seed's direction.
                acceptedDirections(end + 1) = lastDirection; %#ok<AGROW> The region size is data dependent.
            end
        end
    end

    [x, y, z] = ind2sub(gridSize, find(region));
    regionSubscripts = [x, y, z];
end

function volume = bounding_volume(lower, upper)
    extent = upper - lower;
    volume = extent(1) * extent(2) * extent(3);
end
