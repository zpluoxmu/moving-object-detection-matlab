function [localOccupancy, referenceOccupancy] = compute_subvoxel_occupancy(points, subvoxelSize, countThreshold)
%COMPUTE_SUBVOXEL_OCCUPANCY Measure occupancy on a local subvoxel grid.
%   The grid spans the point set bounding box. A subvoxel is occupied if
%   it contains strictly more than COUNTTHRESHOLD points.
%   LOCALOCCUPANCY divides the occupied count by the number of cells in
%   the local grid. REFERENCEOCCUPANCY uses CEIL(0.3/SUBVOXELSIZE)^3
%   cells as the denominator, corresponding to a reference side of 0.3 m.

    validateattributes(subvoxelSize, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'positive'}, mfilename, 'subvoxelSize');
    if isempty(points)
        localOccupancy = 0;
        referenceOccupancy = 0;
        return;
    end
    origin = min(points, [], 1);
    gridSize = max(1, ceil((max(points, [], 1) - origin) ./ subvoxelSize));
    subscripts = min(gridSize, max(1, ceil((points - origin) ./ subvoxelSize)));
    voxelIds = sub2ind(gridSize, subscripts(:, 1), subscripts(:, 2), subscripts(:, 3));
    counts = accumarray(voxelIds, 1, [prod(gridSize), 1]);
    occupiedCount = nnz(counts > countThreshold);
    localOccupancy = occupiedCount / prod(gridSize);

    referenceSide = ceil(0.3 / subvoxelSize);
    referenceOccupancy = occupiedCount / (referenceSide * referenceSide * referenceSide);
end
