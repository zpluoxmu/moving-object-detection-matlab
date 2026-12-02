function figures = plot_mtc_results(result, isMultiscene)
%PLOT_MTC_RESULTS Plot MTC distributions and classification results.

    colors = [0.85 0.33 0.10; 0.00 0.45 0.74; 0.47 0.67 0.19; 0.50 0.50 0.50];
    figures = gobjects(0, 1);
    figures(end + 1, 1) = plotDistributions(result, colors);
    figures(end + 1, 1) = plotDensityAndCdf(result, colors);
    figures(end + 1, 1) = plotClassifier(result, colors);
    figures(end + 1, 1) = plotGeometry(result, colors);
    if ~isempty(result.tsne_coords)
        figures(end + 1, 1) = plotEmbedding(result, colors);
    end
    if isMultiscene
        figures(end + 1, 1) = plotScenes(result, colors);
    end
end

function fig = plotDistributions(result, colors)
    scores = result.mtc_scores;
    [fig, left, right] = figurePair('MTC distributions');
    groupBoxplot(left, scores, result.category, result.cat_names);
    ylabel(left, 'MTC score');
    title(left, 'MTC scores by category');

    % Use the largest finite score below 2 as the upper bin edge.
    maxScore = max(scores(isfinite(scores) & scores < 2));
    if ~isempty(maxScore) && maxScore > 0
        edges = linspace(0, maxScore, 50);
        for category = 1:4
            values = scores(result.category == category & scores < maxScore);
            counts = histcounts(values, edges);
            if any(counts)
                bar(right, edges(1:end - 1), counts / sum(counts), 0.9 / 4, ...
                    'FaceColor', colors(category, :), 'FaceAlpha', 0.6, ...
                    'EdgeColor', 'none', 'DisplayName', result.cat_names{category});
            end
        end
    end
    xlabel(right, 'MTC score');
    ylabel(right, 'Relative frequency');
    title(right, 'MTC histogram');
    showLegend(right, 'best');
end

function fig = plotDensityAndCdf(result, colors)
    [fig, left, right] = figurePair('MTC density and cumulative distribution');
    for category = 1:4
        scores = result.mtc_scores(result.category == category);
        scores = sort(scores(isfinite(scores)));
        if isempty(scores)
            continue
        end
        if numel(scores) >= 5
            groupColor = colors(category, :);
            if scores(1) ~= scores(end)
                [density, coordinates] = ksdensity(scores, 'npoints', 80);
                scaled = 0.35 * density / max(density);
                fill(left, [category + scaled, fliplr(category - scaled)], ...
                    [coordinates, fliplr(coordinates)], groupColor, ...
                    'FaceAlpha', 0.5, 'EdgeColor', groupColor, 'LineWidth', 0.8);
            end
            medianScore = median(scores);
            quartiles = prctile(scores, [25, 75]);
            plot(left, category + [-0.12, 0.12], [medianScore, medianScore], 'k-', 'LineWidth', 2);
            plot(left, [category, category], quartiles, 'k-', 'LineWidth', 1.5);
            for quartile = quartiles(:).'
                plot(left, category + [-0.06, 0.06], [quartile, quartile], 'k-');
            end
        end
        plot(right, scores, (1:numel(scores)) / numel(scores), 'LineWidth', 2, ...
            'Color', colors(category, :), 'DisplayName', result.cat_names{category});
    end
    addScoreThreshold(left, result.threshold_score, 'verticalValue');
    groupTicks(left, result.cat_names);
    ylabel(left, 'MTC score');
    title(left, 'Violin plots (groups with at least 5 scores)');
    addScoreThreshold(right, result.threshold_score, 'horizontalValue');
    xlabel(right, 'MTC score');
    ylabel(right, 'Cumulative proportion');
    title(right, 'Empirical cumulative distribution');
    showLegend(right, 'southeast');
end

function fig = plotClassifier(result, colors)
    [fig, left, right] = figurePair('MTC classification');
    for comparison = 1:3
        if ~isempty(result.roc_fpr{comparison})
            label = sprintf('MO vs %s (AUC %.3f)', result.cat_names{comparison + 1}, ...
                result.auc_values(comparison));
            plot(left, result.roc_fpr{comparison}, result.roc_tpr{comparison}, ...
                'Color', colors(comparison + 1, :), 'LineWidth', 2, 'DisplayName', label);
        end
    end
    plot(left, [0, 1], [0, 1], '--', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
    xlim(left, [0, 1]);
    ylim(left, [0, 1]);
    xlabel(left, 'False positive rate');
    ylabel(left, 'True positive rate');
    title(left, 'ROC: moving vs static');
    showLegend(left, 'southeast');

    bars = bar(right, 1:4, [result.below_pct, result.above_pct], 'stacked');
    bars(1).FaceColor = colors(1, :);
    bars(2).FaceColor = [0.7 0.7 0.7];
    for category = 1:4
        below = result.below_pct(category);
        above = result.above_pct(category);
        if below > 5
            annotateBar(right, category, below / 2, sprintf('%.1f%%', below));
        end
        if above > 5
            annotateBar(right, category, below + above / 2, sprintf('%.1f%%', above));
        end
    end
    groupTicks(right, result.cat_names);
    ylim(right, [0, 105]);
    ylabel(right, 'Proportion (%)');
    title(right, sprintf('Classification at MTC %.4g', result.threshold_score));
    legend(right, bars, {'Moving (MTC below threshold)', 'Static (at or above threshold)'}, ...
        'Location', 'best');
end

function fig = plotGeometry(result, colors)
    [fig, left, right] = figurePair('MTC and voxel geometry');
    scores = result.mtc_scores;
    for category = 1:4
        mask = result.category == category & isfinite(scores);
        if any(mask)
            scatter(left, result.linearity(mask), scores(mask), 36, colors(category, :), 'filled', ...
                'MarkerFaceAlpha', 0.4, 'DisplayName', result.cat_names{category});
            scatter(right, category + result.jitter(mask), scores(mask), 20, ...
                colors(category, :), 'filled', 'MarkerFaceAlpha', 0.35);
        end
    end
    addScoreThreshold(left, result.threshold_score, 'verticalValue');
    xlabel(left, 'PCA linearity');
    ylabel(left, 'MTC score');
    title(left, 'MTC score vs linearity');
    showLegend(left, 'best');

    addScoreThreshold(right, result.threshold_score, 'verticalValue');
    groupTicks(right, result.cat_names);
    ylabel(right, 'MTC score');
    title(right, 'Jittered per-voxel MTC scores');
end

function fig = plotEmbedding(result, colors)
    [fig, left, right] = figurePair('MTC t-SNE embedding');
    coordinates = result.tsne_coords;
    categories = result.category(result.tsne_row_indices);
    scores = result.mtc_scores(result.tsne_row_indices);
    for category = 1:4
        mask = categories == category;
        if any(mask)
            scatter(left, coordinates(mask, 1), coordinates(mask, 2), 25, ...
                colors(category, :), 'filled', 'MarkerFaceAlpha', 0.5, ...
                'DisplayName', result.cat_names{category});
        end
    end
    title(left, 't-SNE by voxel category');
    showLegend(left, 'best');
    scatter(right, coordinates(:, 1), coordinates(:, 2), 25, scores, 'filled', ...
        'MarkerFaceAlpha', 0.5);
    colorScale = colorbar(right);
    colorScale.Label.String = 'MTC score';
    if max(scores) > 0
        clim(right, [0, max(scores)]);
    end
    title(right, 't-SNE by MTC score');
    for axesHandle = [left, right]
        xlabel(axesHandle, 't-SNE dimension 1');
        ylabel(axesHandle, 't-SNE dimension 2');
    end
end

function fig = plotScenes(result, colors)
    [fig, left, right] = figurePair('MTC across scenes');
    counts = result.scene_cat_counts;
    barSceneIds = 1:result.num_scenes;
    if result.num_scenes == 1
        % With one row of data MATLAB treats the category counts as a vector.
        counts = [counts; NaN(1, 4)];
        barSceneIds = [1, 2];
    end
    bars = bar(left, barSceneIds, counts, 'stacked');
    for category = 1:4
        bars(category).FaceColor = colors(category, :);
        bars(category).FaceAlpha = 0.8;
    end
    for scene = 1:result.num_scenes
        cumulative = 0;
        for category = 1:4
            count = counts(scene, category);
            if count > 0
                annotateBar(left, scene, cumulative + count / 2, num2str(count));
            end
            cumulative = cumulative + count;
        end
    end
    groupTicks(left, result.scene_names);
    ylabel(left, 'Voxel count');
    title(left, 'Category counts by scene');
    legend(left, bars, result.cat_names, 'Location', 'best');

    groupBoxplot(right, result.mtc_scores, result.scene_source, result.scene_names);
    addScoreThreshold(right, result.threshold_score, 'verticalValue');
    ylabel(right, 'MTC score');
    title(right, 'MTC scores by scene');
end

function [fig, left, right] = figurePair(name)
    fig = figure('Name', name, 'NumberTitle', 'off', 'Color', 'w', ...
        'Position', [100, 100, 1080, 480]);
    layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    left = nexttile(layout);
    right = nexttile(layout);
    for axesHandle = [left, right]
        hold(axesHandle, 'on');
        grid(axesHandle, 'on');
        box(axesHandle, 'on');
        axesHandle.FontSize = 11;
    end
end

function groupBoxplot(axesHandle, scores, groups, names)
    mask = isfinite(scores);
    if any(mask)
        positions = unique(groups(mask));
        boxplot(axesHandle, scores(mask), groups(mask), ...
            'Positions', positions, 'Labels', names(positions));
    end
    groupTicks(axesHandle, names);
end

function groupTicks(axesHandle, names)
    set(axesHandle, 'XTick', 1:numel(names), 'XTickLabel', names, 'TickLabelInterpreter', 'none');
    xlim(axesHandle, [0.5, numel(names) + 0.5]);
end

function addScoreThreshold(axesHandle, threshold, scoreDirection)
    label = sprintf('Threshold %.4g', threshold);
    if strcmp(scoreDirection, 'horizontalValue')
        xline(axesHandle, threshold, '--r', label, 'HandleVisibility', 'off');
    else
        yline(axesHandle, threshold, '--r', label, 'HandleVisibility', 'off');
    end
end

function annotateBar(axesHandle, x, y, label)
    text(axesHandle, x, y, label, 'HorizontalAlignment', 'center', ...
        'FontSize', 10, 'Color', 'w', 'FontWeight', 'bold');
end

function showLegend(axesHandle, location)
    if ~isempty(findobj(axesHandle, '-property', 'DisplayName', '-not', 'DisplayName', ''))
        legend(axesHandle, 'show', 'Location', location);
    end
end
