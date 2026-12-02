function result = run_three_view_detection(inputData, options)
%RUN_THREE_VIEW_DETECTION Detect and evaluate regions using three-view LCC and DTV.
%   INPUTDATA is a numeric matrix or a path to a numeric text file. Columns
%   1:5 contain X, Y, Z, binary point label, and nonnegative object ID.
%   RESULT includes candidates, accepted regions, point/voxel metrics,
%   and object IoU if GroundTruthDirectory is specified.
%   EvaluationRegions can replace the regions used for evaluation with
%   existing N-by-3 matrices. Otherwise the regions from this run are used.
%   OutputDirectory, if supplied, must name a new directory. The run writes
%   result.mat there. By default this function does not write files.
    arguments
        inputData
        options.VoxelSize (1,1) double {mustBePositive,mustBeFinite} = 0.5
        options.MinPoints (1,1) double {mustBeInteger,mustBePositive} = 40
        options.MaxPoints (1,1) double {mustBeInteger,mustBePositive} = 900
        options.SampleRate (1,1) double {mustBeGreaterThan(options.SampleRate,0),mustBeLessThanOrEqual(options.SampleRate,1)} = 0.10
        options.NumNeighbors (1,1) double {mustBeInteger,mustBePositive} = 20
        options.LineThreshold (1,1) double {mustBeNonnegative,mustBeFinite} = 0.001
        options.MergeThreshold (1,1) double {mustBeNonnegative,mustBeFinite} = 0.01
        options.ScoreThreshold (1,1) double {mustBeFinite} = 0.3999
        options.OccupancyThreshold (1,1) double {mustBeNonnegative,mustBeLessThanOrEqual(options.OccupancyThreshold,1)} = 0.08
        options.GrowthScoreThreshold (1,1) double {mustBeFinite} = 0.8
        options.MaxSeeds (1,1) double {mustBeInteger,mustBeNonnegative} = 10
        options.RandomSeed (1,1) double {mustBeInteger,mustBeNonnegative,mustBeLessThan(options.RandomSeed,4294967296)} = 0
        options.EvaluationRegions cell = {}
        options.GroundTruthDirectory (1,1) string = ""
        options.OutputDirectory (1,1) string = ""
    end

    if options.MinPoints > options.MaxPoints
        error('PointCloudDetection:PointCountRange', 'MinPoints must be no greater than MaxPoints.');
    end
    if options.OutputDirectory ~= "" && isfolder(options.OutputDirectory)
        error('PointCloudDetection:OutputExists', 'OutputDirectory must name a new directory.');
    end
    if (ischar(inputData) && isrow(inputData)) || (isstring(inputData) && isscalar(inputData))
        data = read_point_cloud_matrix(inputData, 5);
    else
        data = inputData;
    end
    validateattributes(data, {'numeric'}, {'2d','real','finite','nonempty'}, mfilename, 'inputData');
    if size(data, 2) < 5
        error('PointCloudDetection:InputColumns', 'Expected columns X, Y, Z, label, object ID.');
    end
    points = double(data(:, 1:3));
    pointLabels = double(data(:, 4));
    objectIds = double(data(:, 5));
    if any(~ismember(pointLabels, [0, 1])) || any(objectIds < 0 | objectIds ~= fix(objectIds))
        error('PointCloudDetection:InputLabels', 'Point labels must be 0/1 and object IDs nonnegative integers.');
    end
    [gtObjects, gtFileNames] = load_ground_truth_objects(options.GroundTruthDirectory);
    previousRng = rng;
    restoreRng = onCleanup(@() rng(previousRng));
    rng(options.RandomSeed, 'twister');

    [voxelCells, voxelCounts, voxelLabels, voxelObjectIds] = voxelize_labeled_point_cloud( ...
        points, options.VoxelSize, pointLabels, objectIds);
    [nx, ny, nz] = size(voxelCells);
    candidates = filter_candidate_voxels(points, voxelCells, voxelCounts, ...
        options.MinPoints, options.MaxPoints, options.VoxelSize, nx, ny, nz);
    numCandidates = size(candidates, 1);
    candidateIndices = zeros(numCandidates, 3);
    scores = zeros(numCandidates, 1);
    directions = zeros(numCandidates, 1);
    linePoints = cell(numCandidates, 1);
    occupancy = NaN(numCandidates, 1);
    for i = 1:numCandidates
        candidateIndices(i, :) = candidates{i, 2};
        [~, scores(i), ~, ~, linePoints{i}, directions(i)] = score_voxel_three_views( ...
            candidates{i, 1}, options.SampleRate, options.NumNeighbors, ...
            options.LineThreshold, options.MergeThreshold);
    end
    for i = find(scores < options.ScoreThreshold).'
        occupancy(i) = compute_line_coverage(linePoints{i}, candidates{i, 1});
    end
    selected = find(scores < options.ScoreThreshold & occupancy > options.OccupancyThreshold);
    seedIndices = candidateIndices(selected, :);
    selectedLinear = sub2ind([nx, ny, nz], seedIndices(:, 1), seedIndices(:, 2), seedIndices(:, 3));
    truePositive = nnz(voxelLabels(selectedLinear) == 1);
    detectedObjectIds = unique(voxelObjectIds(selectedLinear));
    metrics.voxel = precision_recall(truePositive, numel(selected), sum(voxelLabels(:)));
    metrics.voxel.dcr = nnz(detectedObjectIds > 0) / max(voxelObjectIds(:));

    grownRegions = cell(0, 1);
    grownVoxelGroups = cell(0, 1);
    visitedIndices = zeros(0, 3);
    for i = 1:min(options.MaxSeeds, numel(selected))
        seed = seedIndices(i, :);
        % Skip the seed when each coordinate has been visited on its axis.
        if i > 1 && all(arrayfun(@(axis) any(visitedIndices(:, axis) == seed(axis)), 1:3))
            continue;
        end
        candidateId = selected(i);
        regionIndices = grow_voxel_region(i, seed, voxelCounts, ...
            nx, ny, nz, scores(candidateId), directions(candidateId), points, ...
            voxelCells, options.SampleRate, options.NumNeighbors, ...
            options.LineThreshold, options.MergeThreshold, options.GrowthScoreThreshold, ...
            candidateIndices, scores, directions);
        visitedIndices = [visitedIndices; regionIndices]; %#ok<AGROW>
        regionPoints = filter_region(regionIndices, voxelCells, points, options, i == 1);
        if ~isempty(regionPoints)
            grownRegions{end+1, 1} = regionPoints; %#ok<AGROW>
            grownVoxelGroups{end+1, 1} = regionIndices; %#ok<AGROW>
        end
    end

    evaluationRegions = grownRegions;
    if ~isempty(options.EvaluationRegions)
        evaluationRegions = options.EvaluationRegions(:);
        for i = 1:numel(evaluationRegions)
            validateattributes(evaluationRegions{i}, {'numeric'}, ...
                {'2d','ncols',3,'real','finite'}, mfilename, 'EvaluationRegions');
        end
    end
    mergedRegions = merge_overlapping_regions(evaluationRegions);
    predictedPoints = vertcat(zeros(0, 3), mergedRegions{:});
    truePoints = points(pointLabels == 1, :);
    truePositive = size(intersect(predictedPoints, truePoints, 'rows'), 1);
    metrics.point = precision_recall(truePositive, size(predictedPoints, 1), size(truePoints, 1));
    [metrics.objectIoU.perObject, metrics.objectIoU.mean] = ...
        match_instances_by_overlap(gtObjects, mergedRegions);
    metrics.objectIoU.groundTruthFiles = gtFileNames;

    % Prepare candidate labels and score intensities for inspection.
    candidateLinear = sub2ind([nx, ny, nz], candidateIndices(:, 1), ...
        candidateIndices(:, 2), candidateIndices(:, 3));
    intensityPoints = cell(numCandidates, 1);
    if numCandidates > 0
        intensity = floor(255 * (scores - min(scores)) / (max(scores) - min(scores)));
        for i = 1:numCandidates
            xyz = candidates{i, 1};
            intensityPoints{i} = [xyz, repmat(intensity(i), size(xyz, 1), 1)];
        end
    end

    result.options = options;
    result.candidateIndices = candidateIndices;
    result.scores = scores;
    result.directions = directions;
    result.occupancy = occupancy;
    result.selectedCandidateIds = selected;
    result.seedIndices = seedIndices;
    result.candidatePoints = candidates(:, 1);
    result.groundTruthPositiveCandidateIds = find(voxelLabels(candidateLinear) == 1);
    result.candidateIntensityPoints = intensityPoints;
    result.grownVoxelGroups = grownVoxelGroups;
    result.grownRegions = grownRegions;
    result.mergedRegions = mergedRegions;
    result.predictedPoints = predictedPoints;
    result.metrics = metrics;
    if options.OutputDirectory ~= ""
        create_run_output_directory(options.OutputDirectory);
        save(fullfile(options.OutputDirectory, 'result.mat'), 'result', '-v7.3');
    end
end

function regionPoints = filter_region(indices, voxelCells, points, options, isFirstSeed)
    regionPoints = zeros(0, 3);
    if size(indices, 1) <= 3
        return;
    end
    gridSize = [size(voxelCells, 1), size(voxelCells, 2), size(voxelCells, 3)];
    linearIndices = sub2ind(gridSize, indices(:, 1), indices(:, 2), indices(:, 3));
    pointIndices = cellfun(@(ids) ids(:), voxelCells(linearIndices), 'UniformOutput', false);
    allPoints = points(vertcat(pointIndices{:}), :);
    if isempty(allPoints) || max(allPoints(:, 3)) - min(allPoints(:, 3)) <= 2 * options.VoxelSize
        return;
    end
    if ~(compute_pca_shape_features(allPoints) < 0.5)
        return;
    end
    % Fit lines in the last voxel and normalize coverage by the full region.
    lastVoxelPoints = points(pointIndices{end}, :);
    [~, score, ~, ~, linePoints] = score_voxel_three_views(lastVoxelPoints, ...
        options.SampleRate, options.NumNeighbors, options.LineThreshold, options.MergeThreshold);
    coverage = length(collect_line_support_points(linePoints)) / size(allPoints, 1);
    minCoverage = 0.01;
    if isFirstSeed
        minCoverage = 0.1;
    end
    if score < 1.7 && coverage > minCoverage && ...
            compute_subvoxel_occupancy(allPoints, options.VoxelSize * 0.2, 0) >= 0.4
        regionPoints = allPoints;
    end
end

function merged = merge_overlapping_regions(regions)
    % Merge overlapping regions in a single forward pass.
    merged = cell(0, 1);
    regions = regions(~cellfun(@isempty, regions));
    while ~isempty(regions)
        seed = regions{1};
        regions(1) = [];
        for i = 1:numel(regions)
            if ~isempty(intersect(seed, regions{i}, 'rows'))
                seed = union(seed, regions{i}, 'rows');
                regions{i} = [];
            end
        end
        merged{end+1, 1} = seed; %#ok<AGROW>
        regions = regions(~cellfun(@isempty, regions));
    end
end

function metrics = precision_recall(truePositive, numPredicted, numActual)
    metrics.precision = truePositive / numPredicted;
    metrics.recall = truePositive / numActual;
    metrics.f1 = 2 * metrics.precision * metrics.recall / ...
        (metrics.precision + metrics.recall);
    metrics.truePositive = truePositive;
    metrics.numPredicted = numPredicted;
    metrics.numActual = numActual;
end
