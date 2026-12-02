function [coverage, coveredCount] = compute_line_coverage(lineSupports, voxelPoints)
%COMPUTE_LINE_COVERAGE Compute the proportion of voxel points covered by line supports.
%   COVEREDCOUNT counts merged XYZ rows. COVERAGE divides this quantity by
%   the number of voxel points. If no voxel points are available it is 0.

    coveredCount = size(collect_line_support_points(lineSupports), 1);
    coverage = 0;
    if ~isempty(voxelPoints)
        coverage = coveredCount / size(voxelPoints, 1);
    end
end
