function XYZ = display_model(display_profile, rgb)
% display_model - Convert display RGB values to CIE XYZ
%
% For PQ Rec.2020 displays: PQ decode -> linear Rec.2020 RGB -> XYZ

    % PQ decode to linear luminance (cd/m^2)
    rgb_lin = pq2lin(rgb);

    % Rec.2020 linear RGB to XYZ using rgb2xyz_m2020
    % rgb2xyz_m2020 expects NxMx3, so reshape if input is Nx3
    if ismatrix(rgb_lin) && size(rgb_lin, 2) == 3
        rgb_lin = reshape(rgb_lin, size(rgb_lin,1), 1, 3);
        XYZ = rgb2xyz_m2020(rgb_lin);
        XYZ = reshape(XYZ, [], 3);
    else
        XYZ = rgb2xyz_m2020(rgb_lin);
    end
end
