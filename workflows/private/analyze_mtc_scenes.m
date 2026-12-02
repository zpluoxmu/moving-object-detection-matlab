function result = analyze_mtc_scenes(dataFiles, isMultiscene, varargin)
%ANALYZE_MTC_SCENES Collect, summarize, and optionally export voxels.

    workflowName = 'run_mtc_distribution_analysis';
    outputFilename = 'exp2_results.mat';
    if isMultiscene
        workflowName = 'run_multiscene_mtc_analysis';
        outputFilename = 'MTC_analysis_results.mat';
    end
    options = parseOptions(workflowName, varargin{:});
    dataFiles = normalizeScenes(dataFiles);
    validateOutputPath(options);

    callerRandomState = rng;
    restoreRandomState = onCleanup(@() rng(callerRandomState));

    numScenes = size(dataFiles, 1);
    sceneData = cell(numScenes, 1);
    sceneCounts = zeros(numScenes, 4);
    for sceneIndex = 1:numScenes
        sceneData{sceneIndex} = collectSceneData(dataFiles{sceneIndex, 1}, ...
            dataFiles{sceneIndex, 2}, options);
        for category = 1:4
            sceneCounts(sceneIndex, category) = nnz(sceneData{sceneIndex}.category == category);
        end
    end

    result = summarizeScenes(sceneData, dataFiles, sceneCounts, options);
    if ~isMultiscene
        result.data_file_path = dataFiles{1, 1};
    end
    result.options = options;
    figureHandles = gobjects(0, 1);
    if options.MakePlots
        figureHandles = plot_mtc_results(result, isMultiscene);
    end
    if ~isempty(options.OutputDirectory)
        create_run_output_directory(options.OutputDirectory);
        if options.ExportVoxels
            for sceneIndex = 1:numScenes
                sceneDirectory = options.OutputDirectory;
                if isMultiscene
                    sceneDirectory = fullfile(sceneDirectory, sprintf('scene_%02d', sceneIndex));
                end
                exportVoxels(sceneData{sceneIndex}, result.cat_names, sceneDirectory);
            end
        end
        resultFile = fullfile(options.OutputDirectory, outputFilename);
        save(resultFile, '-struct', 'result');
        if options.Verbose
            fprintf('Saved MTC results to %s\n', resultFile);
        end
    end
    result.figures = figureHandles;
end

function options = parseOptions(workflowName, varargin)
    parser = inputParser;
    parser.FunctionName = workflowName;
    parser.PartialMatching = false;
    addParameter(parser, 'VoxelSize', 0.5, @(x) isFiniteScalar(x) && x > 0);
    addParameter(parser, 'MinPoints', 40, @(x) isIntegerScalar(x) && x >= 4);
    addParameter(parser, 'MaxPoints', 900, @(x) isIntegerScalar(x) && x >= 4);
    addParameter(parser, 'SampleRate', 0.10, @(x) isFiniteScalar(x) && x > 0 && x <= 1);
    addParameter(parser, 'NumNeighbors', 40, @(x) isIntegerScalar(x) && x >= 3);
    addParameter(parser, 'LineThreshold', 0.01, @(x) isFiniteScalar(x) && x >= 0);
    addParameter(parser, 'MergeThreshold', 0.01, @(x) isFiniteScalar(x) && x >= 0);
    addParameter(parser, 'ScoreThreshold', 0.2999, @isFiniteScalar);
    addParameter(parser, 'RandomSeed', 42, @(x) isIntegerScalar(x) && x >= 0 && x < 2^32);
    addParameter(parser, 'MaxTSNESamples', 3000, @(x) isIntegerScalar(x) && x >= 3);
    addParameter(parser, 'MakePlots', false, @isLogicalScalar);
    addParameter(parser, 'RunTSNE', false, @isLogicalScalar);
    addParameter(parser, 'ExportVoxels', false, @isLogicalScalar);
    addParameter(parser, 'OutputDirectory', '', @isTextScalar);
    addParameter(parser, 'Verbose', true, @isLogicalScalar);
    parse(parser, varargin{:});
    options = parser.Results;
    options.OutputDirectory = char(options.OutputDirectory);
    if options.MaxPoints < options.MinPoints
        error('PointCloudDetection:PointLimits', 'MaxPoints must be greater than or equal to MinPoints.');
    end
end

function dataFiles = normalizeScenes(dataFiles)
    if isstring(dataFiles) && all(~ismissing(dataFiles), 'all')
        dataFiles = cellstr(dataFiles);
    end
    if ~iscell(dataFiles) || ~ismatrix(dataFiles) || size(dataFiles, 2) ~= 2 || isempty(dataFiles)
        error('PointCloudDetection:SceneList', ...
            'Supply an N-by-2 cell array or string matrix of point files and scene names.');
    end
    for index = 1:numel(dataFiles)
        value = dataFiles{index};
        if ~isTextScalar(value) || isempty(strtrim(char(value)))
            error('PointCloudDetection:SceneList', 'Point files and scene names must be nonempty text.');
        end
        dataFiles{index} = char(value);
    end
end

function validateOutputPath(options)
    path = options.OutputDirectory;
    if isempty(path)
        if options.ExportVoxels
            error('PointCloudDetection:OutputRequired', 'ExportVoxels requires an OutputDirectory.');
        end
    elseif isfolder(path) || isfile(path)
        error('PointCloudDetection:OutputExists', 'OutputDirectory must be a new directory: %s', path);
    elseif isempty(strtrim(path))
        error('PointCloudDetection:InvalidOutput', 'OutputDirectory must be a valid, nonblank path.');
    end
end

function scene = collectSceneData(filename, sceneName, options)
    rawPoints = read_point_cloud_matrix(filename, 5);
    xyz = rawPoints(:, 1:3);
    movingLabels = rawPoints(:, 4);
    if any(movingLabels ~= 0 & movingLabels ~= 1)
        error('PointCloudDetection:InvalidLabels', 'Column 4 must contain binary moving labels in %s.', filename);
    end
    [voxelGrid, voxelCounts, gtGrid] = voxelize_labeled_point_cloud( ...
        xyz, options.VoxelSize, movingLabels, rawPoints(:, 5));
    gridSize = [size(voxelGrid, 1), size(voxelGrid, 2), size(voxelGrid, 3)];
    selected = filter_candidate_voxels(xyz, voxelGrid, voxelCounts, options.MinPoints, ...
        options.MaxPoints, options.VoxelSize, gridSize(1), gridSize(2), gridSize(3));
    numVoxels = size(selected, 1);
    if options.Verbose
        fprintf('%s | %d points, %d selected voxels\n', sceneName, size(xyz, 1), numVoxels);
    end

    scores = zeros(numVoxels, 1);
    geometry = zeros(numVoxels, 3);
    labels = zeros(numVoxels, 1);
    voxelIndex = zeros(numVoxels, 3);
    rng(options.RandomSeed);
    for index = 1:numVoxels
        points = selected{index, 1};
        gridIndex = selected{index, 2};
        [~, scores(index)] = score_voxel_three_views(points, options.SampleRate, ...
            options.NumNeighbors, options.LineThreshold, options.MergeThreshold);
        labels(index) = gtGrid(gridIndex(1), gridIndex(2), gridIndex(3));
        voxelIndex(index, :) = gridIndex;
        [~, geometry(index, :)] = compute_pca_shape_features(points);
    end

    % Assign each static voxel by its largest PCA descriptor.
    [~, dominant] = max(geometry, [], 2);
    category = dominant + 1;
    category(labels == 1) = 1;
    scene = struct('scores', scores, 'geometry', geometry, 'labels', labels, ...
        'category', category, 'voxel_index', voxelIndex);
    if options.ExportVoxels
        scene.voxel_points = selected(:, 1);
    end
end

function result = summarizeScenes(sceneData, dataFiles, sceneCounts, options)
    records = vertcat(sceneData{:});
    scores = vertcat(records.scores);
    labels = vertcat(records.labels);
    category = vertcat(records.category);
    geometry = vertcat(records.geometry);

    result = struct();
    result.mtc_scores = scores;
    result.gt_labels = labels;
    result.category = category;
    result.cat_names = {'MO', 'LS', 'PS', 'SS'};
    result.linearity = geometry(:, 1);
    result.planarity = geometry(:, 2);
    result.scattering = geometry(:, 3);
    result.data_files = dataFiles;
    result.scene_names = dataFiles(:, 2);
    result.scene_cat_counts = sceneCounts;
    result.scene_source = repelem((1:numel(records)).', sum(sceneCounts, 2));
    result.voxel_index = vertcat(records.voxel_index);
    result.num_scenes = numel(records);
    result.num_total = numel(scores);
    result.cat_counts = sum(sceneCounts, 1).';
    result.threshold_score = options.ScoreThreshold;
    result.stats = [result.cat_counts, NaN(4, 3)]; % [count, mean, median, std]
    result.below_count = zeros(4, 1);
    result.above_count = zeros(4, 1);
    result.below_pct = NaN(4, 1);
    result.above_pct = NaN(4, 1);
    result.auc_values = NaN(3, 1);
    result.roc_fpr = cell(3, 1);
    result.roc_tpr = cell(3, 1);
    result.ranksum_p = NaN(3, 1);
    result.ranksum_u = NaN(3, 1);
    result.ranksum_z = NaN(3, 1);
    result.finite_count = zeros(4, 1);
    result.jitter = NaN(size(scores));
    moving = scores(category == 1 & isfinite(scores));
    for group = 1:4
        groupScores = scores(category == group);
        if ~isempty(groupScores)
            result.stats(group, 2:4) = [mean(groupScores), median(groupScores), std(groupScores)];
        end
        groupMask = category == group & isfinite(scores);
        finiteScores = scores(groupMask);
        result.finite_count(group) = numel(finiteScores);
        if isempty(finiteScores)
            continue
        end
        result.below_count(group) = nnz(finiteScores < options.ScoreThreshold);
        result.above_count(group) = nnz(finiteScores >= options.ScoreThreshold);
        result.below_pct(group) = 100 * (result.below_count(group) / numel(finiteScores));
        result.above_pct(group) = 100 * (result.above_count(group) / numel(finiteScores));

        % Generate jitter in category order before computing t-SNE.
        if options.MakePlots || options.RunTSNE
            result.jitter(groupMask) = (rand(numel(finiteScores), 1) - 0.5) * 0.6;
        end
        if group > 1 && ~isempty(moving)
            position = group - 1;
            [result.ranksum_p(position), ~, rankStats] = ranksum(moving, finiteScores);
            result.ranksum_u(position) = rankStats.ranksum - numel(moving) * (numel(moving) + 1) / 2;
            if isfield(rankStats, 'zval')
                result.ranksum_z(position) = rankStats.zval;
            end
            binaryLabels = [ones(size(moving)); zeros(size(finiteScores))];
            [result.roc_fpr{position}, result.roc_tpr{position}, ~, result.auc_values(position)] = ...
                perfcurve(binaryLabels, -[moving; finiteScores], 1);
        end
    end
    [result.tsne_coords, result.tsne_row_indices] = computeEmbedding([scores, geometry], options);
    if options.Verbose
        fprintf('Pooled voxel counts [MO LS PS SS]: %d %d %d %d\n', result.cat_counts);
        fprintf('ROC AUC (MO vs LS, PS, SS): %.4f %.4f %.4f\n', result.auc_values);
    end
end

function [coordinates, indices] = computeEmbedding(features, options)
    coordinates = zeros(0, 2);
    indices = zeros(0, 1);
    if ~options.RunTSNE
        return
    end
    indices = find(all(isfinite(features), 2));
    if numel(indices) < 3
        indices = zeros(0, 1);
        if options.Verbose
            fprintf('Skipped t-SNE: fewer than three finite feature rows.\n');
        end
        return
    end
    features = features(indices, :);
    featureStd = std(features, 0, 1);
    featureStd(featureStd == 0) = 1;
    features = (features - mean(features, 1)) ./ featureStd;
    if size(features, 1) > options.MaxTSNESamples
        rng(options.RandomSeed);
        sampled = randperm(size(features, 1), options.MaxTSNESamples);
        features = features(sampled, :);
        indices = indices(sampled);
    end
    coordinates = tsne(features, 'Distance', 'euclidean', ...
        'NumDimensions', 2, 'Perplexity', min(30, size(features, 1) - 1));
end

function exportVoxels(scene, names, outputDirectory)
    counts = zeros(4, 1);
    for group = 1:4
        create_run_output_directory(fullfile(outputDirectory, names{group}));
    end
    for index = 1:numel(scene.category)
        group = scene.category(index);
        counts(group) = counts(group) + 1;
        filename = fullfile(outputDirectory, names{group}, ...
            sprintf('%s_%02d.txt', names{group}, counts(group)));
        writeVoxelFile(filename, scene.voxel_points{index}, scene.scores(index), scene.geometry(index, :));
    end
end

function writeVoxelFile(filename, xyz, score, geometry)
    [fileId, message] = fopen(filename, 'w');
    if fileId < 0
        error('PointCloudDetection:ExportFailed', 'Could not open %s: %s', filename, message);
    end
    closeFile = onCleanup(@() fclose(fileId));
    fprintf(fileId, '# MTC=%.4f lin=%.4f plan=%.4f scat=%.4f npts=%d\n', ...
        score, geometry(1), geometry(2), geometry(3), size(xyz, 1));
    fprintf(fileId, '%.17g %.17g %.17g\n', xyz.');
    [message, number] = ferror(fileId);
    if number ~= 0
        error('PointCloudDetection:ExportFailed', 'Could not write %s: %s', filename, message);
    end
end

function tf = isFiniteScalar(value)
    tf = isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value);
end

function tf = isIntegerScalar(value)
    tf = isFiniteScalar(value) && value == fix(value);
end

function tf = isTextScalar(value)
    tf = (ischar(value) && (isrow(value) || isempty(value))) || ...
        (isstring(value) && isscalar(value) && ~ismissing(value));
end

function tf = isLogicalScalar(value)
    tf = islogical(value) && isscalar(value);
end
