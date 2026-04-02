function out = cm_colorspace_transform( in, M )
% cm_colorspace_transform - Apply a 3x3 colour transformation matrix
%
% out = cm_colorspace_transform( in, M )
%
% in  - input colour values, can be an image (h x w x 3) or colour vectors (n x 3)
% M   - 3x3 transformation matrix
% out - transformed colour values, same size as input

    original_size = size(in);
    in = reshape(in, [], 3);

    out = (M * in')';

    out = reshape(out, original_size);
end
