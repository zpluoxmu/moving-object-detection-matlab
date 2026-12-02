function [iouByObject, meanIoU] = match_instances_by_overlap(groundTruthObjects, predictedObjects)
%MATCH_INSTANCES_BY_OVERLAP Match each GT object to the first unused XYZ overlap.
%   Inputs are cell arrays of point matrices with XYZ in the first three
%   columns. Order matters. Unmatched GT objects score zero; no GT yields
%   NaN for the mean. Row set operations count unique XYZ coordinates.

    iouByObject = zeros(numel(groundTruthObjects), 1);
    unused = true(numel(predictedObjects), 1);
    for gtIndex = 1:numel(groundTruthObjects)
        if isempty(groundTruthObjects{gtIndex})
            continue;
        end
        gtXYZ = groundTruthObjects{gtIndex}(:, 1:3);
        for predictionIndex = 1:numel(predictedObjects)
            if ~unused(predictionIndex) || isempty(predictedObjects{predictionIndex})
                continue;
            end
            predictedXYZ = predictedObjects{predictionIndex}(:, 1:3);
            overlap = intersect(gtXYZ, predictedXYZ, 'rows');
            if ~isempty(overlap)
                combined = union(gtXYZ, predictedXYZ, 'rows');
                iouByObject(gtIndex) = size(overlap, 1) / size(combined, 1);
                unused(predictionIndex) = false;
                break;
            end
        end
    end
    meanIoU = mean(iouByObject);
end
