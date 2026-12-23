function [excluded, audit] = capsule_overlap_quartet_exclusion( ...
        tall, globalSites, sites, stimulus)
%CAPSULE_OVERLAP_QUARTET_EXCLUSION Exclude site trials in overlap quartets.
nStim = numel(tall);
assert(mod(nStim, 8) == 0, 'Expected eight stimuli per geometry block.');
[found, localSite] = ismember(sites(:), globalSites(:));
assert(all(found) && numel(unique(sites)) == numel(sites), ...
    'Selected sites do not match the geometry rows.');
assert(all(stimulus >= 1 & stimulus <= nStim & ...
    stimulus == floor(stimulus)), 'Invalid trial stimulus number.');

hasCenter = isfinite(tall(1).T.x_px(localSite)) & ...
    isfinite(tall(1).T.y_px(localSite));
overlap = false(numel(sites), nStim);
for s = 1:nStim
    overlap(:, s) = logical(tall(s).T.overlap(localSite));
end
assert(~any(any(overlap(~hasCenter, :))), ...
    'A site without an RF center was marked as overlapping.');

quartetOverlap = false(numel(sites), nStim / 4);
for q = 1:nStim / 4
    block = floor((q - 1) / 2);
    if mod(q, 2) == 1
        members = block * 8 + [1 2 5 6];
    else
        members = block * 8 + [3 4 7 8];
    end
    flags = overlap(:, members);
    assert(all(all(flags == flags(:, 1))), ...
        'Overlap status differs within quartet %d.', q);
    quartetOverlap(:, q) = flags(:, 1);
end

excluded = overlap(:, stimulus(:))';
audit = struct('nSites', numel(sites), ...
    'nSitesWithoutRF', nnz(~hasCenter), ...
    'nSiteQuartetsExcluded', nnz(quartetOverlap), ...
    'nSitesAffected', nnz(any(quartetOverlap, 2)), ...
    'nSiteTrialsExcluded', nnz(excluded));
end
