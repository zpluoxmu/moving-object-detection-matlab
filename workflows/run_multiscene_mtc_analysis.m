function result = run_multiscene_mtc_analysis(dataFiles, varargin)
%RUN_MULTISCENE_MTC_ANALYSIS Compare pooled voxel scores from several scenes.
%   RESULT = RUN_MULTISCENE_MTC_ANALYSIS(DATAFILES) processes each scene
%   independently using the same parameters. DATAFILES is an N-by-2 cell
%   array or string matrix with rows [point file, scene name]. Each file is
%   numeric text with columns [x y z movingLabel objectId ...].
%
%   RESULT.scene_source maps each row of the pooled MTC and geometry arrays
%   to its 1-based DATAFILES row. The pooled statistics
%   weight each voxel equally, without reweighting for scene size.
%
%   The name-value options match RUN_MTC_DISTRIBUTION_ANALYSIS. A new
%   OutputDirectory receives MTC_analysis_results.mat. ExportVoxels places
%   each scene in a numbered subdirectory. MakePlots also adds a per-scene
%   comparison figure.
%
%   See also RUN_MTC_DISTRIBUTION_ANALYSIS.

    result = analyze_mtc_scenes(dataFiles, true, varargin{:});
end
