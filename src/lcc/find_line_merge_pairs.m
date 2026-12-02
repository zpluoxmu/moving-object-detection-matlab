function [pairs, nextPair] = find_line_merge_pairs(lineParameters, mergeThreshold)
%FIND_LINE_MERGE_PAIRS Find merge pairs by proximity of slopes and intercepts.
%   Pairs are selected from the fifth line onward by nearest slope and
%   intercept. NEXTPAIR is the next slot in PAIRS. With no match, PAIRS
%   is [0, 0] and NEXTPAIR is 1.

    pairs = zeros(1, 2);
    nextPair = 1;
    if size(lineParameters, 1) < 5
        return;
    end

    coefficients = lineParameters(:, 1:2);
    [distances, neighbors] = pdist2(coefficients, coefficients, ...
        'euclidean', 'Smallest', 2);
    for lineId = 5:size(coefficients, 1)
        if distances(2, lineId) < mergeThreshold && ~ismember(lineId, pairs(:, 2))
            pairs(nextPair, :) = [lineId, neighbors(2, lineId)];
            nextPair = nextPair + 1;
        end
    end
end
