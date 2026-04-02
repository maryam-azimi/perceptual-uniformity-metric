function out = xyz2rgb_m2020(inp)
% xyz2rgb_m2020 - Convert XYZ to linear Rec.2020 RGB
%
% Inverse of rgb2xyz_m2020

    % Rec.2020 XYZ to RGB matrix (inverse of the RGB to XYZ matrix)
    mRGB2XYZ = [0.6370, 0.1446, 0.1689;
                0.2627, 0.6780, 0.0593;
                0.0000, 0.0281, 1.0610];
    mXYZ2RGB = inv(mRGB2XYZ)';

    original_size = size(inp);
    out = reshape(inp, [], 3) * mXYZ2RGB;
    out = reshape(out, original_size);
end
