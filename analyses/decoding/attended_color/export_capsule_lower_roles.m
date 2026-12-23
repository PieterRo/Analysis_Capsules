function export_capsule_lower_roles(outputDir, strataDir)
% Export lower-area capsule membership using the established stimulus masks.
cfg = config();
if nargin < 2
    strataDir = fullfile(cfg.repoRoot,'tmp','nilson_same_capsule_recap');
end
addpath(fullfile(cfg.repoRoot,'core','decoding'));
areas = {'V1','V4'};
for monkey = 'NF'
    if monkey=='N'
        name = 'nilson';
        geometryDir = cfg.matDir;
        nStim = 384;
    else
        name = 'figaro';
        geometryDir = fullfile(fileparts(cfg.resultsRoot),'Figaro files');
        nStim = 216;
    end
    src = load(fullfile(strataDir, ...
        [name '_attention_strata_inputs.mat']),'sites','area','p','effect','stimulus','roles');
    selected = false(size(src.sites));
    roles = zeros(nStim,numel(src.sites),'int8');
    for k=1:2
        nm = ['Tall_' areas{k}];
        S = load(fullfile(geometryDir,[nm '_lines_' monkey '.mat']),nm,'RFrange');
        tall = S.(nm);
        [ids,order] = sort([tall.stimNum]);
        assert(isequal(ids,1:nStim));
        tall = tall(order);
        if isfield(S,'RFrange')
            globalSites = double(S.RFrange(:));
        else
            start = 1;
            if k==2
                assert(monkey=='N');
                start = 513;
            end
            globalSites = (start:start+height(tall(1).T)-1)';
        end
        selectedArea = src.area==k & ~ismember(src.sites,analysis_excluded_sites(monkey));
        [present,local] = ismember(src.sites(selectedArea),globalSites);
        assert(all(present) && numel(unique(local))==numel(local));
        for id=1:nStim
            T = tall(id).T;
            assignment = string(T.assignment(local));
            overlap = logical(T.overlap(local));
            roles(id,selectedArea) = int8((assignment=="target" & ~overlap) - ...
                (assignment=="distractor" & ~overlap));
        end
        assert(isequal(roles(src.stimulus,selectedArea),int8(src.roles(:,selectedArea))), ...
            'New lower-area stimulus roles do not match the archived roles.');
        selected = selected | selectedArea;
    end
    sites = src.sites(selected);
    area = src.area(selected);
    p = src.p(selected);
    effect = src.effect(selected);
    roles = roles(:,selected);
    save(fullfile(outputDir,[monkey '_lower_roles.mat']), ...
        'sites','area','p','effect','roles','-v7');
    fprintf('%s: verified all archived roles; exported %d lower-area sites.\n',monkey,numel(sites));
end
end
