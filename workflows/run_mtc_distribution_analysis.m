function result = run_mtc_distribution_analysis(dataFile, varargin)
%RUN_MTC_DISTRIBUTION_ANALYSIS Compare MTC scores in a single labeled scene.
%   RESULT = RUN_MTC_DISTRIBUTION_ANALYSIS(DATAFILE) reads a numeric text
%   file with columns [x y z movingLabel objectId ...]. Moving labels are
%   binary (0 = static, 1 = moving).
%
%   RESULT contains the per-voxel MTC scores, PCA descriptors, category
%   assignments, rank tests, ROC/AUC, and threshold counts and percentages.
%
%   Name-value options:
%     VoxelSize, MinPoints, MaxPoints                0.5, 40, 900
%     SampleRate, NumNeighbors                      0.10, 40
%     LineThreshold, MergeThreshold, ScoreThreshold 0.01, 0.01, 0.2999
%     RandomSeed, MaxTSNESamples                    42, 3000
%     MakePlots, RunTSNE, ExportVoxels               false, false, false
%     Verbose                                      true
%     OutputDirectory                              '' (no files)
%
%   If supplied, OutputDirectory must be a new directory. It receives
%   exp2_results.mat. ExportVoxels also writes category folders of XYZ
%   text files in that directory. MakePlots opens figures; RunTSNE adds
%   the embedding and, with MakePlots, its figure. Neither is required
%   for the quantitative summary.
%
%   See also RUN_MULTISCENE_MTC_ANALYSIS.

    result = analyze_mtc_scenes({dataFile, 'Scene 1'}, false, varargin{:});
end
