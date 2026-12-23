function OUT = Plot_Capsule_Background_Color_Overlap_Distance_Timecourses_NF(varargin)
% Supp Fig 3c background contrast, split by quartet-relative overlap distance.

p = inputParser;
p.addParameter('AnalysisDir', '', @(x) ischar(x) || isstring(x));
p.parse(varargin{:});
cfg = config();
addpath(fullfile(cfg.repoRoot, 'core', 'decoding'));
analysisDir = char(p.Results.AnalysisDir);
if isempty(analysisDir)
    analysisDir = fullfile(cfg.repoRoot, 'tmp', ...
        'capsule_background_color_overlap_distance', ...
        'it_global_median');
end
input = load(fullfile(analysisDir, 'overlap_distance_analysis.mat'), 'OUT');
split = input.OUT;
source = readtable(fullfile(split.sourceDir, ...
    'attended_color_transfer_sites_NF.csv'));
areas = {'IT'};
monkeys = {'Nilson', 'Figaro'};
groups = {'near', 'far'};
commonTimeMs = (-185:10:485)';
OUT = struct('timeMs', commonTimeMs, 'distanceDefinition', ...
    split.distanceDefinition, 'splitDefinition', split.splitDefinition, ...
    'minQuartetsPerGroup', split.minQuartetsPerGroup, ...
    'medianDistanceDeg', split.medianDistanceDeg);
curveRows = table();
distanceRows = split.observations(:, ...
    {'Monkey', 'Area', 'SiteGlobal', 'Quartet', ...
    'DistanceGroup', 'OverlapDistanceDeg'});

for a = 1:numel(areas)
    area = areas{a};
    pooled = cell(1, 2);
    for m = 1:numel(monkeys)
        monkey = monkeys{m};
        selected = split.sites(split.sites.Area == area & ...
            split.sites.Monkey == monkey & ...
            split.sites.NNearQuartets >= split.minQuartetsPerGroup & ...
            split.sites.NFarQuartets >= split.minQuartetsPerGroup, :);
        preference = source(string(source.Area) == area & ...
            string(source.Monkey) == monkey, :);
        [found, sourceIndex] = ismember(selected.SiteGlobal, ...
            preference.SiteGlobal);
        assert(all(found), '%s %s source preference is missing.', ...
            monkey, area);
        signs = sign(preference.OnYellowMinusPurple(sourceIndex));
        assert(all(isfinite(signs) & signs ~= 0));

        if strcmp(monkey, 'Nilson')
            responsePath = fullfile(cfg.matDir, 'Resp_capsules_N_d20.mat');
            suffix = 'N';
            loadArgs = {'cfg', cfg};
            nStim = 384;
        else
            responsePath = fullfile(cfg.resultsDir, ...
                'Resp_capsules_F_d12.mat');
            suffix = 'F';
            loadArgs = {'cfg', cfg, 'sessions', [1 2 3], ...
                'dayCol', 10, 'expectedMaxStim', 216};
            nStim = 216;
        end
        if strcmp(area, 'IT')
            correction = load(fullfile(cfg.resultsDir, ...
                'Capsule_abspeak_normalization', ...
                ['ObjAtt_lines_abspeak_factors_' monkey '.mat']), 'C');
            loadArgs = [loadArgs {'AbsPeakCorrection', correction.C}]; %#ok<AGROW>
        end
        response = load_capsules_struct_exclusion_aware( ...
            responsePath, suffix, loadArgs{:});
        nativeTimeMs = mean(double(response.timeWindows), 2);
        late = nativeTimeMs >= 300 & nativeTimeMs < 500;
        assert(any(late) && size(response.meanAct, 2) == nStim);
        observations = split.observations( ...
            split.observations.Area == area & ...
            split.observations.Monkey == monkey, :);
        siteCurves = cell(1, 2);
        for g = 1:2
            siteCurves{g} = nan(height(selected), numel(commonTimeMs));
        end
        for k = 1:height(selected)
            site = selected.SiteGlobal(k);
            activity = squeeze(double(response.meanAct(site, :, :)));
            assert(isequal(size(activity), [nStim numel(nativeTimeMs)]));
            own = observations.SiteGlobal == site;
            for g = 1:2
                rows = observations(own & ...
                    observations.DistanceGroup == groups{g}, :);
                if g == 1
                    expectedN = selected.NNearQuartets(k);
                    expectedLate = selected.NearEffect(k);
                else
                    expectedN = selected.NFarQuartets(k);
                    expectedLate = selected.FarEffect(k);
                end
                assert(height(rows) == expectedN && expectedN >= 3);
                quartetCurves = nan(height(rows), numel(nativeTimeMs));
                for j = 1:height(rows)
                    members = quartetMembers(rows.Quartet(j));
                    yellow = mod(members(:) - 1, 8) >= 4;
                    assert(all(isfinite(activity(members, :)), 'all'), ...
                        '%s %s site %d quartet %d has missing time bins.', ...
                        monkey, area, site, rows.Quartet(j));
                    quartetCurves(j, :) = ...
                        mean(activity(members(yellow), :), 1) - ...
                        mean(activity(members(~yellow), :), 1);
                end
                nativeCurve = signs(k) * mean(quartetCurves, 1);
                assert(abs(mean(nativeCurve(late)) - expectedLate) < 0.02, ...
                    '%s %s site %d late contrast changed.', ...
                    monkey, area, site);
                interpolated = interp1(nativeTimeMs, nativeCurve', ...
                    commonTimeMs, 'linear')';
                siteCurves{g}(k, :) = movmean( ...
                    interpolated, 3, 2, 'omitnan');
            end
        end
        for g = 1:2
            assert(all(isfinite(siteCurves{g}), 'all'));
            pooled{g} = [pooled{g}; siteCurves{g}];
            OUT.(area).(monkey).(groups{g}) = siteCurves{g};
        end
        OUT.(area).(monkey).siteGlobal = selected.SiteGlobal;
        fprintf('%s %s: %d paired sites.\n', ...
            monkey, area, height(selected));
    end
    OUT.(area).nSites = size(pooled{1}, 1);
    assert(OUT.(area).nSites == size(pooled{2}, 1));
    for g = 1:2
        name = groups{g};
        OUT.(area).(name).curves = pooled{g};
        OUT.(area).(name).mean = mean(pooled{g}, 1, 'omitnan')';
        OUT.(area).(name).sem = ...
            (std(pooled{g}, 0, 1, 'omitnan') / ...
            sqrt(OUT.(area).nSites))';
        OUT.(area).(name).distancesDeg = ...
            distanceRows.OverlapDistanceDeg( ...
            distanceRows.Area == area & ...
            distanceRows.DistanceGroup == name);
        rows = table(repmat(string(area), numel(commonTimeMs), 1), ...
            repmat(string(name), numel(commonTimeMs), 1), ...
            commonTimeMs, OUT.(area).(name).mean, ...
            OUT.(area).(name).sem, ...
            repmat(OUT.(area).nSites, numel(commonTimeMs), 1), ...
            'VariableNames', {'Area', 'DistanceGroup', 'TimeMs', ...
            'Mean', 'SEM', 'NSites'});
        curveRows = [curveRows; rows]; %#ok<AGROW>
    end
end

plotComparison(OUT, areas, commonTimeMs, analysisDir);
writetable(curveRows, fullfile(analysisDir, ...
    'it_overlap_near_far_timecourses.csv'));
writetable(distanceRows, fullfile(analysisDir, ...
    'it_overlap_near_far_plotted_distances.csv'));
save(fullfile(analysisDir, 'it_overlap_near_far_timecourses.mat'), 'OUT');
end

function members = quartetMembers(q)
block = floor((q - 1) / 2);
if mod(q, 2) == 1
    members = block * 8 + [1 2 5 6];
else
    members = block * 8 + [3 4 7 8];
end
end

function plotComparison(OUT, areas, timeMs, outputDir)
colors = [0.05 0.43 0.72; 0.84 0.30 0.22];
fig = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [80 80 760 800]);
topAxes = gobjects(1, numel(areas));
bottomAxes = gobjects(1, numel(areas));
limits = [0 0];
binEdges = sort([1:1:25 OUT.medianDistanceDeg]);
for a = 1:numel(areas)
    area = areas{a};
    topAxes(a) = subplot(2, numel(areas), a, 'Parent', fig);
    hold(topAxes(a), 'on');
    plot(topAxes(a), [0 0], [-10 10], ':', ...
        'Color', [0.60 0.60 0.60], 'LineWidth', 1);
    plot(topAxes(a), [-200 500], [0 0], '-', ...
        'Color', [0.75 0.75 0.75], 'LineWidth', 0.8);
    lines = gobjects(1, 2);
    for g = 1:2
        if g == 1; name = 'near'; else; name = 'far'; end
        mu = OUT.(area).(name).mean;
        sem = OUT.(area).(name).sem;
        fill(topAxes(a), [timeMs; flipud(timeMs)], ...
            [mu-sem; flipud(mu+sem)], colors(g, :), ...
            'FaceAlpha', 0.16, 'EdgeColor', 'none');
        lines(g) = plot(topAxes(a), timeMs, mu, ...
            'Color', colors(g, :), 'LineWidth', 2.1);
        limits(1) = min(limits(1), min(mu-sem));
        limits(2) = max(limits(2), max(mu+sem));
    end
    title(topAxes(a), sprintf('%s  |  %d sites', ...
        area, OUT.(area).nSites), ...
        'FontName', 'Calibri', 'FontSize', 13);
    xlim(topAxes(a), [-200 500]);
    xticks(topAxes(a), -200:100:500);
    xlabel(topAxes(a), 'Time from stimulus onset (ms)');
    if a == 1
        ylabel(topAxes(a), 'Preferred - other (normalized activity)');
        legend(topAxes(a), lines, {'Near overlap', 'Far overlap'}, ...
            'Location', 'northwest', 'Box', 'off');
    end
    set(topAxes(a), 'FontName', 'Calibri', 'FontSize', 10, ...
        'Box', 'off', 'TickDir', 'out');

    bottomAxes(a) = subplot(2, numel(areas), a + numel(areas), ...
        'Parent', fig);
    hold(bottomAxes(a), 'on');
    medians = nan(1, 2);
    for g = [2 1]
        if g == 1; name = 'near'; else; name = 'far'; end
        distances = OUT.(area).(name).distancesDeg;
        medians(g) = median(distances);
        counts = histcounts(distances, binEdges);
        for b = find(counts > 0)
            heightPercent = 100 * counts(b) / numel(distances);
            patch(bottomAxes(a), ...
                [binEdges(b) binEdges(b+1) ...
                binEdges(b+1) binEdges(b)], ...
                [0 0 heightPercent heightPercent], colors(g, :), ...
                'FaceAlpha', 0.55, 'EdgeColor', 'none');
        end
    end
    xlim(bottomAxes(a), [1 25]);
    xticks(bottomAxes(a), 0:5:25);
    xlabel(bottomAxes(a), 'RF-to-overlap distance (deg)');
    if a == 1
        ylabel(bottomAxes(a), 'Site-quartet observations (% of group)');
    end
    text(bottomAxes(a), 0.97, 0.94, ...
        sprintf('Median: %.1f / %.1f deg', medians(1), medians(2)), ...
        'Units', 'normalized', 'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'top', 'FontName', 'Calibri', ...
        'FontSize', 10);
    distanceYLim = ylim(bottomAxes(a));
    plot(bottomAxes(a), ...
        [OUT.medianDistanceDeg OUT.medianDistanceDeg], ...
        [0 distanceYLim(2)], '--k', 'LineWidth', 1);
    text(bottomAxes(a), OUT.medianDistanceDeg + 0.2, ...
        0.84 * distanceYLim(2), ...
        sprintf('Split: %.1f deg', OUT.medianDistanceDeg), ...
        'FontName', 'Calibri', 'FontSize', 10);
    set(bottomAxes(a), 'FontName', 'Calibri', 'FontSize', 10, ...
        'Box', 'off', 'TickDir', 'out');
end
for a = 1:numel(topAxes)
    ylim(topAxes(a), [limits(1) - 0.08, limits(2) + 0.08]);
end
set(topAxes, 'YGrid', 'on', 'GridAlpha', 0.10);
set(bottomAxes, 'YGrid', 'on', 'GridAlpha', 0.10);
print(fig, fullfile(outputDir, ...
    'it_overlap_near_far_timecourses_and_distances.png'), ...
    '-dpng', '-r200');
savefig(fig, fullfile(outputDir, ...
    'it_overlap_near_far_timecourses_and_distances.fig'));
close(fig);
end
