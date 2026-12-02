function write_numeric_matrix(path, values, precision)
%WRITE_NUMERIC_MATRIX Write numeric rows as space separated text.

    fileID = fopen(path, 'wt');
    if fileID < 0
        error('PointCloudDetection:OutputFileOpenFailed', 'Cannot write: %s', path);
    end
    closeFile = onCleanup(@() fclose(fileID));
    columnCount = size(values, 2);
    if ~isempty(values)
        format = [repmat([precision, ' '], 1, columnCount - 1), precision, '\n'];
        fprintf(fileID, format, values.');
    end
end
