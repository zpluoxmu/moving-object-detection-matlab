function [shapeVariance, features] = compute_pca_shape_features(points)
%COMPUTE_PCA_SHAPE_FEATURES Compute linearity, planarity, and scattering.
%   With S1 >= S2 >= S3 denoting the square roots of the PCA variances,
%   FEATURES contains [S1-S2, S2-S3, S3] / S1. SHAPEVARIANCE is the sample
%   variance of these three values. The features and variance are NaN if
%   there are fewer than two points or all point positions are identical.

    if size(points, 1) < 2
        features = nan(1, 3);
        shapeVariance = NaN;
        return;
    end
    [~, ~, latent] = pca(points);
    scales = zeros(3, 1);
    scales(1:numel(latent)) = latent .^ (1 / 2);
    features = [scales(1) - scales(2), scales(2) - scales(3), scales(3)] / scales(1);
    shapeVariance = var(features);
end
