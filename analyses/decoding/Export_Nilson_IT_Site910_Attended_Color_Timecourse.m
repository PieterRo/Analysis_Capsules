function outputFile = Export_Nilson_IT_Site910_Attended_Color_Timecourse(inputFile, outputFile)
%EXPORT_NILSON_IT_SITE910_ATTENDED_COLOR_TIMECOURSE Export saved site traces.

if nargin < 1 || isempty(inputFile)
    cfg = config();
    inputFile = fullfile(cfg.resultsDir, 'Nilson_IT_attended_color_global', ...
        'Nilson_IT_attended_color_timecourses.mat');
end
if nargin < 2 || isempty(outputFile)
    outputFile = fullfile(fileparts(inputFile), ...
        'Nilson_IT_site910_attended_color_mean_timecourse.svg');
end

saved = load(inputFile, 'OUT');
result = saved.OUT;
siteRow = find(result.siteIndexGlobal == 910, 1);
assert(~isempty(siteRow), 'Site 910 is missing from the saved time courses.');
timeMs = result.timeMs(:)';
attendYellow = result.yellowTargetPurpleDistractor(siteRow, :);
attendPurple = result.purpleTargetYellowDistractor(siteRow, :);
assert(isequal(size(timeMs), size(attendYellow), size(attendPurple)), ...
    'The saved traces and time axis have different dimensions.');

fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 720 420]);
plot(timeMs, attendYellow, 'Color', [0.79 0.56 0], 'LineWidth', 2.2);
hold on;
plot(timeMs, attendPurple, 'Color', [0.48 0.26 0.67], 'LineWidth', 2.2);
xline(0, 'k--');
yline(0, 'k:');
xlim([timeMs(1) timeMs(end)]);
xlabel('Time from stimulus onset (ms)');
ylabel('Response (spontaneous SD)');
title('Nilson IT site 910 | mean across matched color configurations');
legend({'Attend yellow', 'Attend purple'}, 'Location', 'northwest', ...
    'Box', 'off');
set(gca, 'Box', 'off', 'FontName', 'Arial', 'FontSize', 11);
print(fig, outputFile, '-dsvg');
close(fig);
end
