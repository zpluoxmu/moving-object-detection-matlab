function result = refine_objects_with_bounding_boxes(dataPath, growthSource, options)
%REFINE_OBJECTS_WITH_BOUNDING_BOXES Refine grown regions using bounding boxes.
%   RESULT = REFINE_OBJECTS_WITH_BOUNDING_BOXES(DATA, GROWTH) reads a numeric
%   scene text file (XYZ, binary point label, optional extra columns) and
%   either a directory containing ini_dynamic_object_<id>.txt files or a
%   cell array of point matrices with XYZ in columns 1:3. It collects full
%   scene rows inside or on the boundary of each growth box.
%
%   GroundTruthDirectory="..." enables exact XYZ instance IoU. The optional
%   OutputDirectory="..." must be a new directory. By default no files are
%   written. Point precision, recall, and F1 use full scene rows.

    arguments
        dataPath (1, 1) string
        growthSource
        options.GroundTruthDirectory (1, 1) string = ""
        options.OutputDirectory (1, 1) string = ""
    end

    scene = read_point_cloud_matrix(dataPath, 4);
    [growthClouds, objectIDs] = read_growth_clouds(growthSource);
    [groundTruth, gtFiles] = load_ground_truth_objects(options.GroundTruthDirectory);

    refinedClouds = cell(size(growthClouds));
    for objectIndex = 1:numel(growthClouds)
        refinedClouds{objectIndex} = extract_bounding_box_points(scene, growthClouds{objectIndex}, false);
    end
    if isempty(refinedClouds)
        allDetectedPoints = scene([], :);
    else
        allDetectedPoints = vertcat(refinedClouds{:});
    end

    referencePoints = scene(scene(:, 4) == 1, :);
    truePositives = size(intersect(allDetectedPoints, referencePoints, 'rows'), 1);
    precision = ratio_or_zero(truePositives, size(allDetectedPoints, 1));
    recall = ratio_or_zero(truePositives, size(referencePoints, 1));
    f1 = ratio_or_zero(2 * precision * recall, precision + recall);

    % Match instances in lexical order of the output filenames.
    names = compose("dynamic_object_%d.txt", objectIDs);
    [~, predictionOrder] = sort(names);
    [iouByObject, meanIoU] = match_instances_by_overlap(groundTruth, refinedClouds(predictionOrder));
    result = struct;
    result.objectIDs = objectIDs;
    result.refinedClouds = refinedClouds;
    result.detectedPointCount = size(allDetectedPoints, 1);
    result.referencePointCount = size(referencePoints, 1);
    result.truePositiveCount = truePositives;
    result.pointMetrics = table(precision, recall, f1, ...
        'VariableNames', {'Precision', 'Recall', 'F1'});
    result.instanceIoU = table(gtFiles, iouByObject, ...
        'VariableNames', {'GroundTruthFile', 'IoU'});
    result.meanIoU = meanIoU;

    if strlength(options.OutputDirectory) > 0
        outputDirectory = create_run_output_directory(options.OutputDirectory);
        for objectIndex = 1:numel(refinedClouds)
            write_numeric_matrix(fullfile(outputDirectory, names(objectIndex)), ...
                refinedClouds{objectIndex}, '%.12f');
        end
        write_numeric_matrix(fullfile(outputDirectory, 'point_metric.txt'), ...
            [precision, recall, f1], '%.12f');
        write_numeric_matrix(fullfile(outputDirectory, 'point_metric_iou.txt'), ...
            [iouByObject.', meanIoU], '%.12f');
    end
end

function [clouds, objectIDs] = read_growth_clouds(growthSource)
    if iscell(growthSource)
        clouds = growthSource(:);
        objectIDs = (1:numel(clouds)).';
        for cloudIndex = 1:numel(clouds)
            cloud = clouds{cloudIndex};
            if ~isnumeric(cloud) || ~isreal(cloud) || ~ismatrix(cloud) ...
                    || (~isempty(cloud) && size(cloud, 2) < 3) ...
                    || ~all(isfinite(cloud(:)))
                error('PointCloudDetection:InvalidGrowthCloud', ...
                    'Growth cloud %d must be a finite numeric point matrix with XYZ.', cloudIndex);
            end
        end
        return;
    end

    if ~(isstring(growthSource) && isscalar(growthSource)) && ~ischar(growthSource)
        error('PointCloudDetection:InvalidGrowthSource', ...
            'Growth source must be a directory or a cell array of point matrices.');
    end
    directory = string(growthSource);
    if ~isscalar(directory) || ~isfolder(directory)
        error('PointCloudDetection:GrowthDirectoryNotFound', 'Growth directory does not exist.');
    end

    entries = dir(fullfile(directory, 'ini_dynamic_object_*.txt'));
    entries = entries(~[entries.isdir]);
    tokens = regexp({entries.name}, '^ini_dynamic_object_([1-9]\d*)\.txt$', 'tokens', 'once');
    valid = ~cellfun(@isempty, tokens);
    entries = entries(valid);
    objectIDs = cellfun(@(token) str2double(token{1}), tokens(valid)).';
    if isempty(entries)
        error('PointCloudDetection:GrowthFilesNotFound', ...
            'No ini_dynamic_object_<id>.txt files were found in: %s', directory);
    end
    if any(~isfinite(objectIDs)) || numel(unique(objectIDs)) ~= numel(objectIDs)
        error('PointCloudDetection:InvalidGrowthID', 'Growth file IDs must be finite and unique.');
    end
    [objectIDs, order] = sort(objectIDs);
    entries = entries(order);
    clouds = cell(numel(entries), 1);
    for fileIndex = 1:numel(entries)
        if entries(fileIndex).bytes == 0
            clouds{fileIndex} = zeros(0, 3);
        else
            clouds{fileIndex} = read_point_cloud_matrix(fullfile(directory, entries(fileIndex).name), 3);
        end
    end
end

function value = ratio_or_zero(numerator, denominator)
    value = 0;
    if denominator > 0
        value = numerator / denominator;
    end
end
