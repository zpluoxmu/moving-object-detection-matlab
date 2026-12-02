function bundleRoot = setup_detection_paths()
%SETUP_DETECTION_PATHS Add the detection and evaluation functions to the MATLAB path.
%   Run from this file's directory to avoid conflicts with functions of
%   the same name. The preprocessing functions are in src/preprocessing.
    bundleRoot = fileparts(mfilename('fullpath'));
    relativePaths = {'workflows', fullfile('src', 'preprocessing'), ...
        fullfile('src', 'lcc'), fullfile('src', 'dtv'), fullfile('src', 'orp')};
    activeFolders = cellfun(@(path) fullfile(bundleRoot, path), relativePaths, ...
        'UniformOutput', false);
    for i = 1:numel(activeFolders)
        addpath(activeFolders{i}, '-begin');
    end
    % MATLAB resolves functions in the current folder before the search path.
    for i = 1:numel(activeFolders)
        files = dir(fullfile(activeFolders{i}, '*.m'));
        for j = 1:numel(files)
            [~, functionName] = fileparts(files(j).name);
            expected = fullfile(activeFolders{i}, files(j).name);
            actual = which(functionName);
            if ispc
                matches = strcmpi(actual, expected);
            else
                matches = strcmp(actual, expected);
            end
            if ~matches
                error('PointCloudDetection:PathShadowing', ...
                    ['MATLAB did not resolve %s to the bundled file. ' ...
                    'Change to the bundle root and rerun setup_detection_paths.'], functionName);
            end
        end
    end
end
