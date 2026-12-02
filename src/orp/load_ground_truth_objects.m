function [objects, fileNames] = load_ground_truth_objects(directory)
%LOAD_GROUND_TRUTH_OBJECTS Read GT text files in filename order for greedy IoU.
%   An empty directory argument disables instance evaluation.

    if strlength(directory) == 0
        objects = cell(0, 1);
        fileNames = strings(0, 1);
        return;
    end
    if ~isfolder(directory)
        error('PointCloudDetection:GroundTruthNotFound', 'Ground truth directory does not exist: %s', directory);
    end

    entries = dir(fullfile(directory, '*.txt'));
    entries = entries(~[entries.isdir]);
    fileNames = sort(string({entries.name})).';
    objects = cell(numel(fileNames), 1);
    for fileIndex = 1:numel(fileNames)
        objects{fileIndex} = read_point_cloud_matrix(fullfile(directory, fileNames(fileIndex)), 3);
    end
end
