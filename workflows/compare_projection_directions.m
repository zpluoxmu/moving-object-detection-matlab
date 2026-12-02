function result = compare_projection_directions(inputData, options)
%COMPARE_PROJECTION_DIRECTIONS Compare projection direction counts.
%   RESULT = COMPARE_PROJECTION_DIRECTIONS(DATA) reads a headerless
%   numeric scene file or an in-memory matrix with XYZ, a 0/1 dynamic point
%   label, and an object ID in columns 1:5. The default compares 3, 5, 7,
%   9, and 13 directions.
%
%   GroundTruthDirectory="..." or GroundTruthObjects={...} adds greedy XYZ
%   instance matching. GroundTruthObjects contains one XYZ matrix per object.
%   When HasGroundTruth is false, MeanIoU is set to zero and should not
%   be interpreted as a measured result.
%   OutputDirectory="..." exports metrics to a new directory.
%   ExportPointClouds=true additionally saves intermediate clouds there.
%   Plot=true opens figures. By default no files or figures are generated.

    arguments
        inputData
        options.DirectionCounts (1, :) double {mustBeMember(options.DirectionCounts, [3, 5, 7, 9, 13])} ...
            = [3, 5, 7, 9, 13]
        options.VoxelSize (1, 1) double {mustBePositive, mustBeFinite} = 0.5
        options.MinPoints (1, 1) double {mustBeInteger, mustBePositive, mustBeFinite} = 40
        options.MaxPoints (1, 1) double {mustBeInteger, mustBePositive, mustBeFinite} = 900
        options.SampleRate (1, 1) double {mustBePositive, mustBeLessThanOrEqual(options.SampleRate, 1)} = 0.10
        options.NumNeighbors (1, 1) double {mustBeInteger, mustBePositive, mustBeFinite} = 40
        options.LineThreshold (1, 1) double {mustBeNonnegative, mustBeFinite} = 0.01
        options.MergeThreshold (1, 1) double {mustBeNonnegative, mustBeFinite} = 0.01
        options.ScoreThreshold (1, 1) double {mustBeNonnegative, mustBeFinite} = 0.2999
        options.OccupancyThreshold (1, 1) double {mustBeNonnegative, mustBeFinite} = 0.18
        options.GrowthScoreThreshold (1, 1) double {mustBeNonnegative, mustBeFinite} = 0.8
        options.MaxSeeds (1, 1) double {mustBeInteger, mustBeNonnegative, mustBeFinite} = 10
        options.GroundTruthDirectory (1, 1) string = ""
        options.GroundTruthObjects cell = {}
        options.OutputDirectory (1, 1) string = ""
        options.ExportPointClouds (1, 1) logical = false
        options.Plot (1, 1) logical = false
        options.Verbose (1, 1) logical = false
    end

    directionCounts = options.DirectionCounts(:);
    configurationCount = numel(directionCounts);
    if configurationCount == 0 || numel(unique(directionCounts)) ~= configurationCount
        error('PointCloudDetection:InvalidDirectionCounts', 'Provide at least one distinct direction count.');
    end
    if options.MinPoints > options.MaxPoints
        error('PointCloudDetection:InvalidVoxelCounts', 'MinPoints cannot exceed MaxPoints.');
    end
    if options.ExportPointClouds && strlength(options.OutputDirectory) == 0
        error('PointCloudDetection:MissingOutputDirectory', 'ExportPointClouds requires OutputDirectory.');
    end

    if isnumeric(inputData)
        validateattributes(inputData, {'numeric'}, {'2d', 'real', 'finite', 'nonempty'}, ...
            mfilename, 'inputData');
        if size(inputData, 2) < 5
            error('PointCloudDetection:InvalidPointData', 'The scene matrix must have at least five columns.');
        end
        rawData = double(inputData);
        sourcePath = '';
    elseif (isstring(inputData) && isscalar(inputData)) || (ischar(inputData) && isrow(inputData))
        rawData = read_point_cloud_matrix(inputData, 5);
        sourcePath = char(inputData);
    else
        error('PointCloudDetection:InvalidPointData', 'Provide a numeric scene matrix or a file path.');
    end
    xyz = rawData(:, 1:3);
    pointLabels = rawData(:, 4);
    objectIDs = rawData(:, 5);
    if any(pointLabels ~= 0 & pointLabels ~= 1)
        error('PointCloudDetection:InvalidPointLabels', 'Column 4 must contain 0/1 point labels.');
    end
    gtXYZ = xyz(pointLabels == 1, :);
    [groundTruth, gtFiles] = read_ground_truth(options);

    [voxelCells, voxelCounts, voxelLabels, voxelObjectIDs] = ...
        voxelize_labeled_point_cloud(xyz, options.VoxelSize, pointLabels, objectIDs);
    [nx, ny, nz] = size(voxelCells);
    candidates = filter_candidate_voxels(xyz, voxelCells, voxelCounts, ...
        options.MinPoints, options.MaxPoints, options.VoxelSize, nx, ny, nz);
    candidateCount = size(candidates, 1);
    candidateVoxelIDs = zeros(candidateCount, 3);
    candidateLinearIDs = zeros(candidateCount, 1);
    for candidateIndex = 1:candidateCount
        index = candidates{candidateIndex, 2};
        candidateVoxelIDs(candidateIndex, :) = index;
        candidateLinearIDs(candidateIndex) = sub2ind([nx, ny, nz], index(1), index(2), index(3));
    end
    positiveCandidateCount = sum(voxelLabels(candidateLinearIDs) == 1);
    % This workflow divides DCR by the maximum voxel object ID.
    maxObjectID = max(0, max(voxelObjectIDs(:)));

    results_voxel = zeros(configurationCount, 6);
    results_point = zeros(configurationCount, 6);
    results_miou = zeros(configurationCount, 2);
    results_module = zeros(configurationCount, 8);
    details = cell(configurationCount, 1);
    callerRng = rng;
    restoreRng = onCleanup(@() rng(callerRng));

    for configurationIndex = 1:configurationCount
        directionCount = directionCounts(configurationIndex);
        [scores, directions, lineClouds, lccSeconds] = score_candidates( ...
            candidates, directionCount, options);
        [selected, occupancies] = select_candidates(candidates, scores, lineClouds, options);

        selectedLinearIDs = candidateLinearIDs(selected);
        truePositiveVoxels = sum(voxelLabels(selectedLinearIDs) == 1);
        [precisionVoxels, recallVoxels, f1Voxels] = prf( ...
            truePositiveVoxels, numel(selected), positiveCandidateCount);
        detectedIDs = voxelObjectIDs(selectedLinearIDs);
        dcr = ratio_or_zero(numel(unique(detectedIDs(detectedIDs > 0))), maxObjectID);

        [growth, dtvSeconds, orpSeconds] = grow_and_refine(selected, candidateVoxelIDs, ...
            scores, directions, xyz, voxelCells, voxelCounts, options);
        merged = merge_overlap({growth.refinedCloud}.');
        if isempty(merged)
            detectedXYZ = zeros(0, 3);
        else
            detectedXYZ = vertcat(merged{:});
        end
        truePositivePoints = size(intersect(detectedXYZ, gtXYZ, 'rows'), 1);
        [precisionPoints, recallPoints, f1Points] = prf( ...
            truePositivePoints, size(detectedXYZ, 1), size(gtXYZ, 1));
        [instanceIoUs, meanIoU] = match_instances_by_overlap(groundTruth, merged);
        if isempty(groundTruth)
            meanIoU = 0;
        end
        totalSeconds = lccSeconds + dtvSeconds + orpSeconds;
        shares = ratio_or_zero([lccSeconds, dtvSeconds, orpSeconds] * 100, totalSeconds);

        results_voxel(configurationIndex, :) = ...
            [directionCount, precisionVoxels, recallVoxels, f1Voxels, dcr, lccSeconds];
        results_point(configurationIndex, :) = ...
            [directionCount, precisionPoints, recallPoints, f1Points, lccSeconds, dtvSeconds];
        results_miou(configurationIndex, :) = [directionCount, meanIoU];
        results_module(configurationIndex, :) = ...
            [directionCount, lccSeconds, dtvSeconds, orpSeconds, totalSeconds, shares];
        details{configurationIndex} = struct( ...
            'DirectionCount', directionCount, 'Scores', scores, 'Directions', directions, ...
            'Occupancies', occupancies, 'SelectedCandidates', selected, 'Growth', growth, ...
            'MergedClouds', {merged}, 'InstanceIoUs', instanceIoUs);

        if options.Verbose
            fprintf('%d directions | selected %d/%d | voxel F1 %.4f | point F1 %.4f | mIoU %.4f\n', ...
                directionCount, numel(selected), candidateCount, f1Voxels, f1Points, meanIoU);
            fprintf('  Module seconds: LCC %.3f, DTV %.3f, ORP %.3f\n', ...
                lccSeconds, dtvSeconds, orpSeconds);
        end
    end

    baselineIndex = find(directionCounts == 3, 1);
    if isempty(baselineIndex)
        baselineIndex = 1;
    end
    if results_voxel(baselineIndex, 6) > 0
        timeRatios = results_voxel(:, 6) / results_voxel(baselineIndex, 6);
    else
        timeRatios = ones(configurationCount, 1);
    end
    result = struct;
    result.Configuration = options;
    result.CandidateVoxelIDs = candidateVoxelIDs;
    result.CandidatePointIDs = voxelCells(candidateLinearIDs);
    result.PositiveCandidateCount = positiveCandidateCount;
    result.GroundTruthFiles = gtFiles;
    result.HasGroundTruth = ~isempty(groundTruth);
    result.Details = vertcat(details{:});
    result.VoxelMetrics = array2table(results_voxel, 'VariableNames', ...
        {'Directions', 'Precision', 'Recall', 'F1', 'DCR', 'LCCSeconds'});
    result.PointMetrics = array2table(results_point, 'VariableNames', ...
        {'Directions', 'Precision', 'Recall', 'F1', 'LCCSeconds', 'DTVSeconds'});
    result.InstanceMetrics = array2table(results_miou, 'VariableNames', {'Directions', 'MeanIoU'});
    result.InstanceMetrics.HasGroundTruth = repmat(result.HasGroundTruth, configurationCount, 1);
    result.ModuleTimings = array2table(results_module, 'VariableNames', ...
        {'Directions', 'LCCSeconds', 'DTVSeconds', 'ORPSeconds', 'TotalSeconds', ...
        'LCCPercent', 'DTVPercent', 'ORPPercent'});
    result.BaselineDirections = directionCounts(baselineIndex);
    result.RelativeMetrics = array2table([directionCounts, ...
        (results_voxel(:, 2:5) - results_voxel(baselineIndex, 2:5)) * 100, ...
        (results_point(:, 2:4) - results_point(baselineIndex, 2:4)) * 100, ...
        (results_miou(:, 2) - results_miou(baselineIndex, 2)) * 100, timeRatios], ...
        'VariableNames', {'Directions', 'DeltaVoxelPrecisionPP', 'DeltaVoxelRecallPP', ...
        'DeltaVoxelF1PP', 'DeltaDCRPP', 'DeltaPointPrecisionPP', 'DeltaPointRecallPP', ...
        'DeltaPointF1PP', 'DeltaMeanIoUPP', 'LCCTimeRatio'});

    if strlength(options.OutputDirectory) > 0
        outputDirectory = create_run_output_directory(options.OutputDirectory);
        writetable(result.VoxelMetrics, fullfile(outputDirectory, 'voxel_metrics.csv'));
        writetable(result.PointMetrics, fullfile(outputDirectory, 'point_metrics.csv'));
        writetable(result.InstanceMetrics, fullfile(outputDirectory, 'instance_metrics.csv'));
        writetable(result.ModuleTimings, fullfile(outputDirectory, 'module_timings.csv'));
        writetable(result.RelativeMetrics, fullfile(outputDirectory, 'relative_metrics.csv'));
        dir_set = options.DirectionCounts;
        data_file_path = sourcePath;
        has_ground_truth = result.HasGroundTruth;
        configuration = options;
        save(fullfile(outputDirectory, 'exp1_results.mat'), 'results_voxel', 'results_point', ...
            'results_miou', 'results_module', 'dir_set', 'data_file_path', ...
            'has_ground_truth', 'configuration');
        if options.ExportPointClouds
            export_point_clouds(outputDirectory, rawData, voxelCells, result);
        end
    end
    result.FigureHandles = gobjects(0, 1);
    if options.Plot
        result.FigureHandles = plot_direction_results(result, baselineIndex);
    end
end

function [objects, fileNames] = read_ground_truth(options)
    if isempty(options.GroundTruthObjects)
        [objects, fileNames] = load_ground_truth_objects(options.GroundTruthDirectory);
        return;
    end
    if strlength(options.GroundTruthDirectory) > 0
        error('PointCloudDetection:MultipleGroundTruthSources', ...
            'Use GroundTruthObjects or GroundTruthDirectory.');
    end
    objects = options.GroundTruthObjects(:);
    fileNames = strings(0, 1);
    for i = 1:numel(objects)
        validateattributes(objects{i}, {'numeric'}, {'2d', 'ncols', 3, 'real', 'finite', 'nonempty'}, ...
            mfilename, 'GroundTruthObjects');
        objects{i} = double(objects{i});
    end
end

function [scores, directions, lineClouds, seconds] = score_candidates(candidates, directionCount, options)
    count = size(candidates, 1);
    scores = zeros(count, 1);
    directions = zeros(count, 1);
    lineClouds = cell(count, 1);
    timer = tic;
    for index = 1:count
        % Reuse each candidate sampling seed across direction counts.
        rng(index);
        if directionCount == 3
            [~, scores(index), ~, ~, lineClouds{index}, directions(index)] = score_voxel_three_views( ...
                candidates{index, 1}, options.SampleRate, options.NumNeighbors, ...
                options.LineThreshold, options.MergeThreshold);
        else
            [~, scores(index), ~, ~, lineClouds{index}, directions(index)] = score_voxel_multiple_views( ...
                candidates{index, 1}, options.SampleRate, options.NumNeighbors, ...
                options.LineThreshold, options.MergeThreshold, directionCount);
        end
    end
    seconds = toc(timer);
end

function [selected, occupancies] = select_candidates(candidates, scores, lineClouds, options)
    count = numel(scores);
    keep = false(count, 1);
    occupancies = nan(count, 1);
    for index = 1:count
        if scores(index) < options.ScoreThreshold
            occupancies(index) = compute_line_coverage(lineClouds{index}, candidates{index});
            keep(index) = occupancies(index) > options.OccupancyThreshold;
        end
    end
    selected = find(keep);
end

function [growth, dtvSeconds, orpSeconds] = grow_and_refine(selected, voxelIDs, scores, ...
        directions, xyz, voxelCells, voxelCounts, options)
    seedCount = min(options.MaxSeeds, numel(selected));
    template = struct('seedOrder', 0, 'seedVoxel', zeros(1, 3), ...
        'voxelIDs', zeros(0, 3), 'growthCloud', zeros(0, 3), 'refinedCloud', zeros(0, 3));
    growth = repmat(template, seedCount, 1);
    covered = zeros(0, 3);
    [nx, ny, nz] = size(voxelCells);
    dtvSeconds = 0;
    orpSeconds = 0;
    grownCount = 0;
    for seedOrder = 1:seedCount
        candidateIndex = selected(seedOrder);
        seedVoxel = voxelIDs(candidateIndex, :);
        if ismember(seedVoxel, covered, 'rows')
            continue;
        end
        timer = tic;
        grownVoxels = grow_voxel_region(seedOrder, seedVoxel, voxelCounts, ...
            nx, ny, nz, scores(candidateIndex), directions(candidateIndex), ...
            xyz, voxelCells, options.SampleRate, options.NumNeighbors, ...
            options.LineThreshold, options.MergeThreshold, options.GrowthScoreThreshold, ...
            voxelIDs, scores, directions);
        rowIndices = cell(size(grownVoxels, 1), 1);
        for voxelIndex = 1:size(grownVoxels, 1)
            index = grownVoxels(voxelIndex, :);
            rows = voxelCells{index(1), index(2), index(3)};
            rowIndices{voxelIndex} = rows(:);
        end
        grownCloud = xyz(vertcat(rowIndices{:}), :);
        dtvSeconds = dtvSeconds + toc(timer);

        refined = zeros(0, 3);
        if ~isempty(grownCloud)
            timer = tic;
            refined = extract_bounding_box_points(xyz, grownCloud, true);
            orpSeconds = orpSeconds + toc(timer);
        end
        grownCount = grownCount + 1;
        growth(grownCount) = struct('seedOrder', seedOrder, 'seedVoxel', seedVoxel, ...
            'voxelIDs', grownVoxels, 'growthCloud', grownCloud, 'refinedCloud', refined);
        covered = [covered; seedVoxel; grownVoxels]; %#ok<AGROW>
    end
    growth = growth(1:grownCount);
end

function merged = merge_overlap(clouds)
    clouds(cellfun(@isempty, clouds)) = [];
    merged = cell(numel(clouds), 1);
    mergedCount = 0;
    while ~isempty(clouds)
        current = clouds{1};
        clouds(1) = [];
        % Visit the remaining clouds once in their current order.
        for index = 1:numel(clouds)
            candidate = clouds{index};
            if ~isempty(intersect(current, candidate, 'rows'))
                current = union(current, candidate, 'rows');
                clouds{index} = [];
            end
        end
        mergedCount = mergedCount + 1;
        merged{mergedCount} = current;
        clouds(cellfun(@isempty, clouds)) = [];
    end
    merged = merged(1:mergedCount);
end

function [precision, recall, f1] = prf(truePositiveCount, predictionCount, referenceCount)
    precision = ratio_or_zero(truePositiveCount, predictionCount);
    recall = ratio_or_zero(truePositiveCount, referenceCount);
    f1 = ratio_or_zero(2 * precision * recall, precision + recall);
end

function value = ratio_or_zero(numerator, denominator)
    value = zeros(size(numerator));
    if denominator > 0
        value = numerator / denominator;
    end
end

function export_point_clouds(outputDirectory, rawData, voxelCells, result)
    candidatesDirectory = create_run_output_directory(fullfile(outputDirectory, 'candidate_voxels'));
    for candidateIndex = 1:size(result.CandidateVoxelIDs, 1)
        index = result.CandidateVoxelIDs(candidateIndex, :);
        rows = voxelCells{index(1), index(2), index(3)};
        path = fullfile(candidatesDirectory, sprintf('voxel_%03d.txt', candidateIndex));
        write_numeric_matrix(path, rawData(rows, 1:5), '%.12f');
    end
    for configurationIndex = 1:numel(result.Details)
        detail = result.Details(configurationIndex);
        runDirectory = create_run_output_directory( ...
            fullfile(outputDirectory, sprintf('directions_%02d', detail.DirectionCount)));
        selectedDirectory = create_run_output_directory(fullfile(runDirectory, 'selected_voxels'));
        growthDirectory = create_run_output_directory(fullfile(runDirectory, 'dtv'));
        refinedDirectory = create_run_output_directory(fullfile(runDirectory, 'orp'));

        for selectedIndex = 1:numel(detail.SelectedCandidates)
            index = result.CandidateVoxelIDs(detail.SelectedCandidates(selectedIndex), :);
            rows = voxelCells{index(1), index(2), index(3)};
            path = fullfile(selectedDirectory, sprintf('voxel_%03d.txt', selectedIndex));
            write_numeric_matrix(path, rawData(rows, 1:3), '%.6f');
        end
        for growthIndex = 1:numel(detail.Growth)
            grown = detail.Growth(growthIndex);
            name = sprintf('seed_%02d.txt', grown.seedOrder);
            write_numeric_matrix(fullfile(growthDirectory, name), grown.growthCloud, '%.6f');
            write_numeric_matrix(fullfile(refinedDirectory, name), grown.refinedCloud, '%.6f');
        end
    end
end

function figures = plot_direction_results(result, baselineIndex)
    voxelMetrics = result.VoxelMetrics;
    pointMetrics = result.PointMetrics;
    timing = result.ModuleTimings;
    directions = voxelMetrics.Directions;
    figures = gobjects(3, 1);

    figures(1) = figure('Name', 'Detection metrics by projection count');
    layout = tiledlayout(figures(1), 1, 2);
    voxelAxes = nexttile(layout);
    plot_metric_panel(voxelAxes, directions, ...
        voxelMetrics{:, {'Precision', 'Recall', 'F1', 'DCR'}}, ...
        voxelMetrics.LCCSeconds, 'Voxel metrics', 'DCR');
    pointAxes = nexttile(layout);
    plottedIoU = result.InstanceMetrics.MeanIoU;
    plottedIoU(~result.InstanceMetrics.HasGroundTruth) = NaN;
    plot_metric_panel(pointAxes, directions, [pointMetrics{:, {'Precision', 'Recall', 'F1'}}, ...
        plottedIoU], voxelMetrics.LCCSeconds, 'Point metrics', 'mIoU');

    figures(2) = figure('Name', 'LCC runtime ratios by projection count');
    ratioAxes = axes('Parent', figures(2));
    bar(ratioAxes, directions, result.RelativeMetrics.LCCTimeRatio);
    xlabel(ratioAxes, 'Projection directions');
    ylabel(ratioAxes, sprintf('LCC time ratio (%d directions = 1)', result.BaselineDirections));
    grid(ratioAxes, 'on');

    figures(3) = figure('Name', 'Module runtime by projection count');
    layout = tiledlayout(figures(3), 1, 2);
    pieAxes = nexttile(layout);
    baselineTimes = timing{baselineIndex, {'LCCSeconds', 'DTVSeconds', 'ORPSeconds'}};
    if any(baselineTimes > 0)
        pie(pieAxes, baselineTimes, {'LCC', 'DTV', 'ORP'});
    end
    title(pieAxes, sprintf('%d directions: %.2f s total', ...
        result.BaselineDirections, timing.TotalSeconds(baselineIndex)));
    moduleAxes = nexttile(layout);
    measuredTimes = timing{:, {'LCCSeconds', 'DTVSeconds', 'ORPSeconds'}};
    if isscalar(directions)
        bar(moduleAxes, categorical({'LCC', 'DTV', 'ORP'}), measuredTimes);
        xlabel(moduleAxes, sprintf('Modules (%d directions)', directions));
    else
        bar(moduleAxes, directions, measuredTimes, 'stacked');
        xlabel(moduleAxes, 'Projection directions');
        legend(moduleAxes, {'LCC', 'DTV', 'ORP'}, 'Location', 'best');
    end
    ylabel(moduleAxes, 'Module time (s)');
    grid(moduleAxes, 'on');
end

function plot_metric_panel(ax, directions, metrics, seconds, titleText, extraMetric)
    yyaxis(ax, 'left');
    hold(ax, 'on');
    markers = {'-o', '-s', '-^', '-d'};
    for column = 1:size(metrics, 2)
        plot(ax, directions, metrics(:, column), markers{column}, 'LineWidth', 1.5);
    end
    ylabel(ax, 'Metric');
    ylim(ax, [0, 1]);
    yyaxis(ax, 'right');
    plot(ax, directions, seconds, '-p', 'LineWidth', 1.5);
    ylabel(ax, 'LCC time (s)');
    xlabel(ax, 'Projection directions');
    title(ax, titleText);
    legend(ax, {'Precision', 'Recall', 'F1', extraMetric, 'LCC time'}, 'Location', 'best');
    grid(ax, 'on');
end
