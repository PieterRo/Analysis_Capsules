function xy = invert_comp4_similarity(xy, transform)
%INVERT_COMP4_SIMILARITY Map display coordinates to canonical object space.

validateattributes(xy, {'numeric'}, {'2d', 'ncols', 2});
required = {'scale', 'rotation', 'sourceOrigin', 'targetOrigin'};
assert(all(isfield(transform, required)), ...
    'Transform lacks one or more required fields.');
assert(isfinite(transform.scale) && transform.scale > 0, ...
    'Transform scale must be finite and positive.');

xy = ((double(xy) - transform.targetOrigin) / transform.scale) / ...
    transform.rotation + transform.sourceOrigin;
end
