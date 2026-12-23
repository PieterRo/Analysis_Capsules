function fig = plot_capsule_gcca_ablation(OUT, areas, monkey)
% Plot observed capsule ablation curves and optional random references.
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', ...
    'Position', [50 50 1000 570]);
t = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
att = [0.03 0.36 0.63];
col = [0.74 0.34 0.10];
T = OUT.summary;
withRandom = OUT.nRandom > 0;
values = [T.AttentionAccuracyPct; T.ColorAccuracyPct];
lossValues = [0; T.AttentionLossPP; T.ColorLossPP];
if withRandom
    values = [values; T.RandomAttentionLowPct; T.RandomColorLowPct; ...
        T.RandomAttentionHighPct; T.RandomColorHighPct];
    lossValues = [0; T.ExcessAttentionLossPP; T.RandomExcessLowPP; T.RandomExcessHighPP];
end
chance = min(50, floor(min(values) / 5) * 5);
accY = [chance - 1, min(101, ceil(max(values) / 5) * 5 + 1)];
lossY = [floor(min(lossValues)), ceil(max(lossValues))] + [-0.5 0.5];
for a = 1:numel(areas)
    use = strcmp(T.Area, areas{a});
    x = T.ComponentsRemoved(use);
    ax = nexttile(t, a);
    yline(ax, 50, ':', 'Color', [0.50 0.50 0.50], 'HandleVisibility', 'off');
    hold(ax, 'on');
    if withRandom
        drawBand(ax, x, T.RandomAttentionLowPct(use), ...
            T.RandomAttentionHighPct(use), 0.16 * att + 0.84);
        drawBand(ax, x, T.RandomColorLowPct(use), ...
            T.RandomColorHighPct(use), 0.16 * col + 0.84);
    end
    A = drawLine(ax, x, T.AttentionAccuracyPct(use), att, 'o');
    C = drawLine(ax, x, T.ColorAccuracyPct(use), col, 's');
    title(ax, areas{a}, 'FontWeight', 'bold');
    styleAxis(ax, accY, x(end));
    if a == 1
        ylabel(ax, 'Balanced accuracy (%)');
        legend(ax, [A C], {'Attention','Color'}, 'Box', 'off', 'Location', 'southwest');
    end
    ax = nexttile(t, a + 3);
    hold(ax, 'on');
    if withRandom
        band = drawBand(ax, x, T.RandomExcessLowPP(use), ...
            T.RandomExcessHighPP(use), [0.88 0.88 0.88]);
        yline(ax, 0, ':', 'Color', [0.50 0.50 0.50]);
        medianLine = plot(ax, x, T.RandomExcessMedianPP(use), '--', ...
            'Color', [0.34 0.34 0.34], 'LineWidth', 1.3);
        observed = drawLine(ax, x, T.ExcessAttentionLossPP(use), [0.15 0.21 0.33], 'o');
        if a == 1
            ylabel(ax, 'Attention loss minus color loss (pp)');
            legend(ax, [observed medianLine band], ...
                {'GCCA','Random median','Random middle 95%'}, ...
                'Location', 'southwest', 'Box', 'off');
        end
    else
        yline(ax, 0, ':', 'Color', [0.50 0.50 0.50]);
        drawLine(ax, x, T.AttentionLossPP(use), att, 'o');
        drawLine(ax, x, T.ColorLossPP(use), col, 's');
        if a == 1; ylabel(ax, 'Accuracy lost (percentage points)'); end
    end
    styleAxis(ax, lossY, x(end));
end
title(t, sprintf('%s | 300-500 ms | %d shared trials | fixed in-sample decoders', ...
    monkey, ...
    numel(OUT.trial)), 'FontSize', 15, 'FontWeight', 'bold');
if withRandom
    xlabel(t, 'Dimensions removed (leading GCCA or random)');
else
    xlabel(t, 'Leading GCCA components removed');
end
end

function h = drawBand(ax, x, lo, hi, color)
h = fill(ax, [x; flipud(x)], [lo; flipud(hi)], color, 'EdgeColor', 'none');
end

function h = drawLine(ax, x, y, color, marker)
h = plot(ax, x, y, 'Color', color, 'LineWidth', 1.8, 'Marker', marker, ...
    'MarkerFaceColor', color, 'MarkerSize', 4.5);
end

function styleAxis(ax, limits, maxComponents)
pad = maxComponents / 40;
xlim(ax, [-pad maxComponents + pad]);
ylim(ax, limits);
if maxComponents <= 10
    tickStep = 2;
else
    tickStep = 5;
end
xticks(ax, unique([0:tickStep:maxComponents maxComponents]));
set(ax, 'FontName', 'Calibri', 'FontSize', 11, 'Box', 'off', ...
    'TickDir', 'out', 'YGrid', 'on', 'GridAlpha', 0.12);
end
