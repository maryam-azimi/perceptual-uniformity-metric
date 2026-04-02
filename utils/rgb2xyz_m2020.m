function out = rgb2xyz_m2020(inp)
    % For 709
	%mRGB2XYZ = [0.4124, 0.3576, 0.1805;
       %         0.2126, 0.7152, 0.0722;
          %      0.0193, 0.1192, 0.9504]';
         
    % For 2020
 	mRGB2XYZ = [0.6370, 0.1446, 0.1689;
                0.2627, 0.6780, 0.0593;
                0.0000, 0.0281, 1.0610]';
    
    original_size = size(inp);
    out = reshape(inp, [], 3) * mRGB2XYZ;
    out = reshape(out, original_size);
end
