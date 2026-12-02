function directory = create_run_output_directory(directory)
%CREATE_RUN_OUTPUT_DIRECTORY Create a fresh directory for one run.

    if isfolder(directory) || isfile(directory)
        error('PointCloudDetection:OutputExists', 'Choose a new output directory: %s', directory);
    end
    [success, message, messageID] = mkdir(directory);
    if ~success || strcmp(messageID, 'MATLAB:MKDIR:DirectoryExists')
        error('PointCloudDetection:CreateOutputFailed', ...
            'Cannot create a fresh output directory %s: %s', directory, message);
    end
end
