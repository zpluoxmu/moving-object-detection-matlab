function [scene, metadata] = generate_synthetic_scene(randomSeed, voxelSize, scenario)
%GENERATE_SYNTHETIC_SCENE Accumulate static background and moving objects.
%   Each moving object uses one static XYZ template. At successive poses
%   the same points are translated by equal increments in a fixed direction.
%   SCENE contains the merged samples [X, Y, Z, movingLabel, objectId], with
%   XYZ in meters and no timestamps or pose numbers. All poses of an object
%   share one label and ID. METADATA.Motion records the generation geometry.
%   SCENARIO selects the column scene or the frame-and-panel scene.

    previousRng = rng;
    rngCleanup = onCleanup(@() rng(previousRng));
    rng(randomSeed, 'twister');

    [roadX, roadY] = meshgrid(0:0.38:29, 0:0.38:42);
    road = [roadX(:), roadY(:), 0.04 * rand(numel(roadX), 1)];
    % Pin the grid origin with one ground point.
    road(1, :) = [0, 0, 0];

    [wallY, wallZ] = meshgrid(5.1:0.26:32.9, 0.3:0.30:12.3);
    wall = [28.08 + 0.02 * rand(numel(wallY), 1), wallY(:), wallZ(:)];

    if scenario == "challenging"
        % The projected silhouettes include connected frame returns and
        % recessed panels separated by gaps in the observed surfaces.
        firstTemplate = frame_with_recessed_panels(1, 0.83, [18, 17]);
        secondTemplate = frame_with_recessed_panels(2, 0.71, [16, 18]);
        [first, motionA] = translate_template(firstTemplate * voxelSize, 1, ...
            voxelSize * [5, 24, 1], voxelSize * [1, 0, 0], 3);
        [second, motionB] = translate_template(secondTemplate * voxelSize, 2, ...
            voxelSize * [16, 29, 1], voxelSize * [0, 1, 0], 3);
        objectNames = ["Moving frame A"; "Moving frame B"];
        fixtures = static_street_fixtures();
        backgroundDescription = "Road, wall, stationary column, poles, and fence";
    else
        firstTemplate = stacked_tracks(0, 0, 0:1, 0.83);
        secondTemplate = stacked_tracks(0, 0, 0:1, 0.71);
        [first, motionA] = translate_template(firstTemplate * voxelSize, 1, ...
            voxelSize * [5, 24, 0], voxelSize * [1, 0, 0], 4);
        [second, motionB] = translate_template(secondTemplate * voxelSize, 2, ...
            voxelSize * [16, 29, 0], voxelSize * [0, 1, 0], 5);
        objectNames = ["Moving column A"; "Moving column B"];
        fixtures = zeros(0, 3);
        backgroundDescription = "Road, wall, and stationary column";
    end
    stationary = stacked_tracks(10, 17, 2:3, 0.77);
    groundTruthObjects = {first; second};
    background = [road; wall; stationary; fixtures] * voxelSize;
    scene = [
        labeled_rows(background, 0, 0)
        labeled_rows(groundTruthObjects{1}, 1, 1)
        labeled_rows(groundTruthObjects{2}, 1, 2)
    ];
    scene = scene(randperm(size(scene, 1)), :);

    metadata = struct;
    metadata.Scenario = scenario;
    metadata.ObjectNames = objectNames;
    metadata.ObjectIds = [1; 2];
    metadata.GroundTruthObjects = groundTruthObjects;
    metadata.Motion = [motionA; motionB];
    metadata.VoxelSize = voxelSize;
    metadata.RandomSeed = randomSeed;
    metadata.BackgroundDescription = backgroundDescription;
end

function points = frame_with_recessed_panels(motionAxis, slope, panelResolution)
    crossAxis = 3 - motionAxis;
    % Coordinates are [across the frame, height] in voxel units. The upright
    % connects to the top rail; the recessed panels sit below that rail.
    railCells = [0, 0; 0, 1; 0, 2; 1, 2; 2, 2; 3, 2];
    blocks = cell(size(railCells, 1) + 2, 1);
    for i = 1:size(railCells, 1)
        offset = zeros(1, 3);
        offset([crossAxis, 3]) = railCells(i, :);
        blocks{i} = track_block(slope) + offset;
    end
    [across, height] = ndgrid(linspace(0.14, 0.80, panelResolution(1)), ...
        linspace(0.16, 0.76, panelResolution(2)));
    for i = 1:2
        panel = zeros(numel(across), 3);
        panel(:, motionAxis) = 0.52 + 0.008 * (rand(numel(across), 1) - 0.5);
        panel(:, crossAxis) = i + 1 + across(:);
        panel(:, 3) = height(:);
        blocks{size(railCells, 1) + i} = panel;
    end
    points = vertcat(blocks{:});
end

function points = static_street_fixtures()
    [fenceX, fenceZ] = ndgrid(10:0.35:21, 0.25:0.28:2.5);
    fence = [fenceX(:), 11 + 0.02 * rand(numel(fenceX), 1), fenceZ(:)];
    % Two thin poles near the paths provide background returns close to
    % the frame boxes, including some points within their bounds.
    z = linspace(0.1, 1.86, 18).';
    left = [7.20 + 0.02 * rand(size(z)), 26.31 + 0.02 * rand(size(z)), z];
    right = [18.31 + 0.02 * rand(size(z)), 30.20 + 0.02 * rand(size(z)), z];
    points = [fence; left; right];
end

function [points, motion] = translate_template(template, objectId, startOffset, stepVector, poseCount)
    % Every pose is a rigid translation of the same sampled points.
    offsets = startOffset + (0:(poseCount - 1)).' * stepVector;
    posePoints = cell(poseCount, 1);
    for pose = 1:poseCount
        posePoints{pose} = template + offsets(pose, :);
    end
    points = vertcat(posePoints{:});
    motion = struct('ObjectId', objectId, 'TemplateXYZ', template, ...
        'PoseCount', poseCount, 'StepVectorMeters', stepVector, ...
        'PoseOffsetsMeters', offsets);
end

function points = stacked_tracks(baseX, baseY, levels, slope)
    boxes = cell(numel(levels), 1);
    for box = 1:numel(levels)
        boxes{box} = track_block(slope) + [baseX, baseY, levels(box)];
    end
    points = vertcat(boxes{:});
end

function points = track_block(slope)
    % Near-parallel tracks provide stable local lines. Several layers and
    % lateral offsets give each block finite 3-D extent and occupancy.
    offsets = -0.36:0.12:0.36;
    trackSamples = cell(numel(offsets), 1);
    for track = 1:numel(offsets)
        offset = offsets(track);
        lowerX = max(0.06, 0.5 + (0.06 - 0.5 - offset) / slope);
        upperX = min(0.94, 0.5 + (0.94 - 0.5 - offset) / slope);
        axisPositions = linspace(lowerX, upperX, 7).';
        trackSamples{track} = [axisPositions, repmat(offset, size(axisPositions))];
    end
    xyTrackBase = vertcat(trackSamples{:});
    % Denser sampling near the ends of the central track produces the
    % anisotropic spread used by the PCA shape filter.
    denseEnds = [linspace(0.06, 0.13, 8), linspace(0.87, 0.94, 8)].';
    xyTrackBase = [xyTrackBase; denseEnds, zeros(size(denseEnds))];
    heights = [0.055, 0.262, 0.469, 0.676, 0.883];
    layers = cell(numel(heights), 1);
    n = size(xyTrackBase, 1);
    for layer = 1:numel(heights)
        % A pair per location gives local subvoxels more than one point,
        % with slight jitter to avoid identical projection coordinates.
        x = repelem(xyTrackBase(:, 1), 2) + 0.003 * (rand(2*n, 1) - 0.5);
        offset = repelem(xyTrackBase(:, 2), 2);
        y = 0.5 + slope * (x - 0.5) + offset + 0.00005 * (rand(2*n, 1) - 0.5);
        z = heights(layer) + 0.003 * (rand(2*n, 1) - 0.5);
        layers{layer} = [x, y, z];
    end
    points = vertcat(layers{:});
end

function rows = labeled_rows(xyz, label, objectId)
    count = size(xyz, 1);
    rows = [xyz, repmat(label, count, 1), repmat(objectId, count, 1)];
end
