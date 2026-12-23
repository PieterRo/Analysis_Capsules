function xy = apply_comp4_similarity(xy, transform)
%APPLY_COMP4_SIMILARITY Map canonical object coordinates to display space.

validateattributes(xy, {'numeric'}, {'2d', 'ncols', 2});
required = {'scale', 'rotation', 'sourceOrigin', 'targetOrigin'};
assert(all(isfield(transform, required)), ...
    'Transform lacks one or more required fields.');

xy = transform.scale * (double(xy) - transform.sourceOrigin) * ...
    transform.rotation + transform.targetOrigin;
end
