function readSite = make_figaro_comp_half_raw_reader(source)
% Read a complete HDF5 channel chunk once while processing adjacent sites.
rawSize = size(source,'ALLMUA');
nSites = rawSize(1);
sitesPerChunk = 11;
loadedFirst = 0;
block = [];
readSite = @read;

    function raw = read(site)
        first = floor((site-1)/sitesPerChunk)*sitesPerChunk+1;
        if first~=loadedFirst
            last = min(first+sitesPerChunk-1,nSites);
            block = source.ALLMUA(first:last,:,:);
            loadedFirst = first;
        end
        raw = double(squeeze(block(site-first+1,:,:)));
    end
end
