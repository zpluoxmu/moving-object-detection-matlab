# Moving object detection in accumulated point clouds

MATLAB workflows for detecting moving objects in spatially aligned LiDAR point clouds. The pipeline voxelizes the input cloud, selects seed voxels using a line covering constraint (LCC), grows regions through six-connected voxel neighbors (DTV), and refines the resulting objects with axis-aligned bounding boxes (ORP). The package also provides a synthetic scene, evaluation metrics, and tools for analyzing motion-trend consistency (MTC) scores.

## Requirements

- MATLAB with support for `arguments` blocks and `Name=Value` syntax.
- Statistics and Machine Learning Toolbox for PCA, nearest-neighbor searches, and the statistical analyses.

## Quick start

Open the package's root folder in MATLAB and run the baseline scene:

```matlab
result = run_synthetic_demo(Scenario="baseline");
```

The demonstration generates one static point cloud template for each moving object. At each successive pose it translates a copy of that template by the same displacement vector, without rotating it or resampling its points. It merges all poses with a road, a wall, and a stationary column. All poses of an object share one instance ID. The accumulated scene has no timestamps or frame IDs; the motion parameters are available separately in `result.SceneMetadata.Motion` for inspection and are not passed to the detector.

| Object | Points per pose | Poses including the starting pose | Step at the default voxel size |
| --- | ---: | ---: | --- |
| Moving column A | 1,300 | 4 | 0.5 m along +X |
| Moving column B | 1,300 | 5 | 0.5 m along +Y |

The scene contains 25,934 points by construction: 11,700 moving samples and 14,234 background points. The translation step is one voxel. `SceneMetadata.Motion` stores the template XYZ points, the step vector, and the translation of every pose in metres.

The demo requires no external data. It prints voxel precision and distinct moving object coverage (DCR), then reports point precision, recall, F1, and instance mean IoU (mIoU) before and after object refinement. `result.ObjectIoU` gives the two IoU values for each object.

```matlab
% Show ground truth and predictions, and save the scene and metric tables.
result = run_synthetic_demo(Scenario="baseline", Plot=true, OutputDirectory="demo_output");

% Compare several projection configurations on the same synthetic scene.
comparison = run_synthetic_demo(Scenario="baseline", DirectionCounts=[3 5 7 9 13]);
```

Both scenes use three projections and random seed 42 by default. The demo does not write files or open figures unless requested. Use `Plot=true` in a MATLAB session with graphics support. If specified, `OutputDirectory` must name a directory that does not exist. The synthetic metrics demonstrate the evaluation procedure and do not represent results on the paper's datasets.

### Challenging scene for object refinement

Calling `run_synthetic_demo()` without options runs this scene.

```matlab
result = run_synthetic_demo(Scenario="challenging");
disp(result.ObjectIoU)
```

This scene contains two moving frame assemblies, each observed at three positions along a straight path. Each assembly has a connected upright and rail, plus two recessed panels. Gaps in the sampled surfaces separate the panels from the frame in the six-neighbor voxel grid. The frame can therefore guide DTV region growth while the panels remain unassigned. The panels lie within the frame's bounding box, so ORP can recover them. The background includes a road, a wall, a stationary column, a fence, and poles near the moving paths. Some pole returns also lie inside the boxes.

The scene is designed to illustrate both the benefit and the cost of bounding box completion. It uses the same detector settings and IoU calculation as the baseline scene. View `PointMetrics` to compare recovered true positives and added false positives, and `ObjectIoU` to compare the per-object IoUs.

In the default challenging run (seed 42, three projections), the scene contains 41,522 points. ORP recovers 3,564 target points and adds 16 background points. Point recall rises from 86.78% to 100.00%, and instance mIoU rises from 86.78% to 99.94% (+13.16 percentage points).

## Run on labeled data

Supply a headerless numeric text file with columns `X Y Z point_label object_id`. Coordinates are in metres, with Z as the vertical axis. Use `point_label=0` and `object_id=0` for static points and `point_label=1` with a positive integer instance ID for moving points. The three-view and projection comparison workflows also accept a numeric matrix in this format. The labels are used for evaluation.

```matlab
setup_detection_paths();
sceneFile = "path/to/labeled_scene.txt";

result = run_three_view_detection(sceneFile);
comparison = compare_projection_directions(sceneFile, DirectionCounts=[3 5 7 9 13]);
```

To compute instance IoU in these workflows, set `GroundTruthDirectory` to a directory containing one numeric `.txt` file per reference object, with XYZ in the first three columns. The projection comparison workflow also accepts a cell array of reference XYZ matrices through `GroundTruthObjects`. To run the synthetic demo on a custom scene, pass its labeled N-by-5 matrix through `Scene`; use unique XYZ rows and include at least one moving object.

| MATLAB entry point | Purpose |
| --- | --- |
| [`run_synthetic_demo`](run_synthetic_demo.m) | Generate a labeled scene, run detection, and report metrics by stage. |
| [`run_three_view_detection`](workflows/run_three_view_detection.m) | Run three-view seed selection, region growing, and evaluation. |
| [`compare_projection_directions`](workflows/compare_projection_directions.m) | Compare detections, metric tables, and timings across projection configurations. |
| [`refine_objects_with_bounding_boxes`](workflows/refine_objects_with_bounding_boxes.m) | Refine existing regions against the input point cloud. |
| [`run_mtc_distribution_analysis`](workflows/run_mtc_distribution_analysis.m) | Analyze MTC score distributions, rank tests, and ROC/AUC for one scene. |
| [`run_multiscene_mtc_analysis`](workflows/run_multiscene_mtc_analysis.m) | Analyze pooled MTC scores across named scenes. |

Run `help` followed by an entry point name for its options and output fields.

## Source layout

| Directory | Contents |
| --- | --- |
| [`src/preprocessing/`](src/preprocessing) | Voxelization, candidate filtering, subvoxel occupancy, and PCA shape features. |
| [`src/lcc/`](src/lcc) | Voxel projections, line fitting and merging, and line coverage. |
| [`src/dtv/`](src/dtv) | Region growing through six-connected voxel neighbors. |
| [`src/orp/`](src/orp) | Bounding box extraction, point cloud file I/O, and instance matching. |
| [`workflows/`](workflows) | Detection, evaluation, and score analysis entry points. |

## Implementation and evaluation conventions

- The preprocessing stage screens voxels by point count, the bounds of their points, grid position, local subvoxel occupancy, and PCA shape variance. It uses the point bounds within each voxel for occupancy.
- Instance IoU uses exact XYZ overlap. A reference object is paired with the first unused overlapping prediction, and unmatched reference objects contribute zero to mIoU. Without reference objects, `compare_projection_directions` reports `HasGroundTruth=false` with `MeanIoU=0` to mark that instance evaluation was skipped.
- The synthetic demo computes DCR using the number of distinct reference objects. The three-view and projection comparison workflows use the maximum voxel object ID as the denominator. For nonconsecutive IDs, use the demo's distinct-object DCR when comparing coverage.
- Object refinement uses closed bounding boxes, preserving all original growth points when they come from the input scene. It can add scene points within the box. If these are background points, IoU can decrease even though the original points are retained.
- Demo metric columns ending in `Percent` use the 0–100 scale. Columns ending in `PP` are differences in percentage points. Module timings exclude preprocessing, final merge, metric calculation, and export.
