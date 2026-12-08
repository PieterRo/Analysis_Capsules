function sites = analysis_excluded_sites(monkey)
% Global channel exclusions apply across sessions and tasks.
monkey = upper(string(monkey));
if ismember(monkey, ["NILSON","MR NILSON"])
    monkey = "N";
elseif monkey == "FIGARO"
    monkey = "F";
end
assert(isscalar(monkey) && ismember(monkey, ["N","F"]), ...
    'Expected monkey N or F.');
path = fullfile(fileparts(mfilename('fullpath')), 'analysis_site_exclusions.csv');
T = readtable(path);
sites = unique(double(T.SiteGlobal(string(T.Monkey) == monkey)));
assert(all(sites > 0 & sites == fix(sites)), 'Invalid global channel ID.');
end
