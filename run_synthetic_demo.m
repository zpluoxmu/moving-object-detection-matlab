function result = run_synthetic_demo(options)
%RUN_SYNTHETIC_DEMO Detect moving objects in a labeled synthetic point cloud.
%   R = RUN_SYNTHETIC_DEMO() accumulates equal translations of static
%   object templates, adds a static background, and runs LCC, DTV, and
%   ORP on the combined cloud without timestamps. It reports seed
%   precision, distinct object coverage (DCR), point precision/recall/F1,
%   and instance mIoU before and after ORP, plus module runtimes.
%
%   R.SceneMetadata.Motion records template points and pose offsets.
%   Scenario="challenging" (default) shows object refinement on recessed panels.
%   Scenario="baseline" uses two solid columns.
%   DirectionCounts=[3 5 7 9 13] compares detector projection counts.
%   Scene accepts a custom numeric matrix [X Y Z point_label object_id].
%   Use unique XYZ rows, binary labels and positive integer instance IDs
%   for moving points (zero for static). VoxelSize defaults to 0.5 m.
%   RandomSeed controls scene generation and defaults to 42.
%   Plot=true shows ground truth and final detections for the first setting.
%   OutputDirectory="..." exports the scene and metrics to a new directory.
%   Verbose=false disables the console summary. All metrics in tables with
%   column names ending in Percent use a 0-100 scale.

    arguments
        options.DirectionCounts (1, :) double {mustBeMember(options.DirectionCounts, [3, 5, 7, 9, 13])} = 3
        options.VoxelSize (1, 1) double {mustBePositive, mustBeFinite} = 0.5
        options.RandomSeed (1, 1) double {mustBeInteger, mustBeNonnegative, mustBeLessThan(options.RandomSeed, 4294967296)} = 42
        options.Scenario (1, 1) string {mustBeMember(options.Scenario, ["baseline", "challenging"])} = "challenging"
        options.Scene double = []
        options.OutputDirectory (1, 1) string = ""
        options.Plot (1, 1) logical = false
        options.Verbose (1, 1) logical = true
    end

    setup_detection_paths();
    outputDirectory = options.OutputDirectory;
    if outputDirectory ~= "" && (isfolder(outputDirectory) || isfile(outputDirectory))
        error('PointCloudDetection:OutputExists', 'Choose a new output directory: %s', outputDirectory);
    end
    if isempty(options.Scene)
        [scene, metadata] = generate_synthetic_scene(options.RandomSeed, options.VoxelSize, options.Scenario);
    else
        scene = options.Scene;
        metadata = struct('Source', "User-supplied scene");
    end
    validateattributes(scene, {'double'}, {'2d', 'ncols', 5, 'nonempty', 'real', 'finite'}, mfilename, 'Scene');
    xyz = scene(:, 1:3);
    labels = scene(:, 4);
    instanceID = scene(:, 5);
    isMoving = labels == 1;
    if any(~ismember(labels, [0, 1])) || any(instanceID ~= fix(instanceID) | instanceID < 0) || ...
            any((instanceID > 0) ~= isMoving) || ~any(isMoving)
        error('PointCloudDetection:DemoLabels', 'Use binary labels, positive integer moving IDs, and zero static IDs.');
    end
    if size(unique(xyz, 'rows'), 1) ~= size(xyz, 1)
        error('PointCloudDetection:DemoDuplicateXYZ', 'Scene coordinates must be unique for point matching.');
    end
    trueIDs = unique(instanceID(isMoving));
    groundTruth = arrayfun(@(id) xyz(instanceID == id, :), trueIDs, 'UniformOutput', false);
    detection = compare_projection_directions(scene, ...
        DirectionCounts=options.DirectionCounts, VoxelSize=options.VoxelSize, ...
        GroundTruthObjects=groundTruth);

    result.Scene = scene;
    result.SceneMetadata = metadata;
    result.Detection = detection;
    [result.LccMetrics, result.PointMetrics, result.ObjectIoU] = ...
        summarize_detection(detection, xyz, isMoving, instanceID, trueIDs, groundTruth);
    scores = result.PointMetrics{:, {'PrecisionPercent', 'RecallPercent', 'F1Percent', 'MeanIoUPercent'}};
    change = scores(2:2:end, :) - scores(1:2:end, :);
    result.OrpChange = array2table([result.LccMetrics.Directions, change], ...
        'VariableNames', {'Directions', 'PrecisionPP', 'RecallPP', 'F1PP', 'MeanIoUPP'});
    result.Timings = detection.ModuleTimings;
    result.Figure = gobjects(0, 1);

    if outputDirectory ~= ""
        create_run_output_directory(outputDirectory);
        write_numeric_matrix(fullfile(outputDirectory, 'scene.txt'), scene, '%.17g');
        writetable(result.LccMetrics, fullfile(outputDirectory, 'lcc_metrics.csv'));
        writetable(result.PointMetrics, fullfile(outputDirectory, 'point_metrics.csv'));
        writetable(result.ObjectIoU, fullfile(outputDirectory, 'object_iou.csv'));
        writetable(result.OrpChange, fullfile(outputDirectory, 'orp_change.csv'));
        writetable(result.Timings, fullfile(outputDirectory, 'module_timings.csv'));
    end
    if options.Verbose
        fprintf('Synthetic point cloud | %d points | %d moving points | %d moving objects | %d candidate voxels\n', ...
            size(scene, 1), nnz(isMoving), numel(trueIDs), size(detection.CandidateVoxelIDs, 1));
        fprintf('\nLCC seed metrics (paper Sections 5.2.1 and 5.3)\n');
        disp(result.LccMetrics);
        fprintf('Point and instance metrics before and after ORP\n');
        disp(result.PointMetrics);
        fprintf('Change after ORP (percentage points)\n');
        disp(result.OrpChange);
        fprintf('Module timings (seconds and percentages)\n');
        disp(result.Timings);
    end
    if options.Plot
        first = detection.Details(1);
        result.Figure = plot_demo(xyz, isMoving, first.MergedClouds, first.DirectionCount);
    end
end

function [lcc, points, objects] = summarize_detection(detection, xyz, isMoving, instanceID, trueIDs, gt)
    numSettings = numel(detection.Details);
    lccRows = zeros(numSettings, 8);
    pointRows = zeros(2 * numSettings, 8);
    stages = repmat(["DTV"; "DTV + ORP"], numSettings, 1);
    iouRows = zeros(numSettings * numel(trueIDs), 4);
    for i = 1:numSettings
        detail = detection.Details(i);
        seeds = detection.CandidatePointIDs(detail.SelectedCandidates);
        majorityMoving = cellfun(@(ids) 2 * nnz(isMoving(ids)) > numel(ids), seeds);
        seedPointIDs = cellfun(@(ids) ids(:), seeds, 'UniformOutput', false);
        seedPointIDs = vertcat(zeros(0, 1), seedPointIDs{:});
        covered = unique(instanceID(seedPointIDs));
        coveredCount = nnz(ismember(trueIDs, covered));
        tpVoxels = nnz(majorityMoving);
        lccRows(i, :) = [detail.DirectionCount, numel(seeds), tpVoxels, ...
            numel(seeds) - tpVoxels, percent(tpVoxels, numel(seeds)), ...
            coveredCount, numel(trueIDs), percent(coveredCount, numel(trueIDs))];

        grownClouds = {detail.Growth.growthCloud};
        [dtvRow, dtvIoU] = summarize_objects(grownClouds, xyz, isMoving, gt);
        [orpRow, orpIoU] = summarize_objects(detail.MergedClouds, xyz, isMoving, gt);
        pointRows((2*i-1):(2*i), :) = [detail.DirectionCount, dtvRow; detail.DirectionCount, orpRow];
        objectRows = (i-1) * numel(trueIDs) + (1:numel(trueIDs));
        iouRows(objectRows, :) = [repmat(detail.DirectionCount, numel(trueIDs), 1), ...
            trueIDs, dtvIoU, orpIoU];
    end
    lcc = array2table(lccRows, 'VariableNames', {'Directions', 'SeedVoxels', 'TPVoxels', ...
        'FPVoxels', 'VoxelPrecisionPercent', 'CoveredObjects', 'TruthObjects', 'DCRPercent'});
    points = array2table(pointRows, 'VariableNames', {'Directions', 'TPPoints', 'FPPoints', ...
        'FNPoints', 'PrecisionPercent', 'RecallPercent', 'F1Percent', 'MeanIoUPercent'});
    points = addvars(points, stages, 'After', 'Directions', 'NewVariableNames', 'Stage');
    objects = array2table(iouRows, 'VariableNames', {'Directions', 'ObjectID', ...
        'DTVIoUPercent', 'FinalIoUPercent'});
end

function [row, objectIoU] = summarize_objects(clouds, xyz, isMoving, gt)
    predicted = predicted_mask(clouds, xyz);
    tp = nnz(predicted & isMoving);
    fp = nnz(predicted & ~isMoving);
    fn = nnz(~predicted & isMoving);
    [objectIoU, meanIoU] = match_instances_by_overlap(gt, clouds);
    row = [tp, fp, fn, percent(tp, tp + fp), percent(tp, tp + fn), ...
        percent(2 * tp, 2 * tp + fp + fn), 100 * meanIoU];
    objectIoU = 100 * objectIoU;
end

function mask = predicted_mask(clouds, xyz)
    clouds = clouds(:);
    points = vertcat(zeros(0, 3), clouds{:});
    mask = ismember(xyz, points, 'rows');
end

function value = percent(numerator, denominator)
    value = NaN;
    if denominator > 0
        value = 100 * numerator / denominator;
    end
end

function fig = plot_demo(xyz, isMoving, clouds, directionCount)
    predicted = predicted_mask(clouds, xyz);
    fig = figure('Name', 'Synthetic point cloud detection', 'Color', 'w');
    layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    axTruth = nexttile(layout);
    show_points(axTruth, xyz, ~isMoving, [0.63, 0.63, 0.63], 'Static');
    show_points(axTruth, xyz, isMoving, [0, 0.45, 0.74], 'Moving');
    title(axTruth, 'Accumulated ground truth');

    axPrediction = nexttile(layout);
    show_points(axPrediction, xyz, ~isMoving & ~predicted, [0.63, 0.63, 0.63], 'True negative');
    show_points(axPrediction, xyz, isMoving & predicted, [0, 0.45, 0.74], 'True positive');
    show_points(axPrediction, xyz, ~isMoving & predicted, [0.85, 0.33, 0.10], 'False positive');
    show_points(axPrediction, xyz, isMoving & ~predicted, [0.49, 0.18, 0.56], 'False negative');
    title(axPrediction, sprintf('DTV + ORP (%d directions)', directionCount));
    for ax = [axTruth, axPrediction]
        xlabel(ax, 'X (m)');
        ylabel(ax, 'Y (m)');
        zlabel(ax, 'Z (m)');
        grid(ax, 'on');
        axis(ax, 'equal');
        view(ax, 3);
        legend(ax, 'Location', 'best');
    end
    linkaxes([axTruth, axPrediction], 'xyz');
end

function show_points(ax, xyz, mask, color, name)
    hold(ax, 'on');
    scatter3(ax, xyz(mask, 1), xyz(mask, 2), xyz(mask, 3), 8, color, 'filled', 'DisplayName', name);
end
