function points = read_point_cloud_matrix(filePath, minimumColumns)
%READ_POINT_CLOUD_MATRIX Read a finite, headerless numeric text matrix.

    if ~isfile(filePath)
        error('PointCloudDetection:PointFileNotFound', 'Point file does not exist: %s', filePath);
    end
    points = load(char(filePath), '-ascii');
    if isempty(points) || size(points, 2) < minimumColumns || ...
            ~isreal(points) || ~all(isfinite(points(:)))
        error('PointCloudDetection:InvalidPointFile', ...
            'Expected nonempty finite numeric text with at least %d columns: %s', ...
            minimumColumns, filePath);
    end
end
