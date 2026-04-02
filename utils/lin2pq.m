function im_pq = lin2pq(hdrIn)

hdrIn(hdrIn<0) = 0;

% The maximum allowed value for PQ is 10000 for HDR frames
Lmax = 10000;
hdrIn = double(hdrIn)./Lmax;

nVal    = 0.15930175781250000;
mVal    = 78.843750000000000;	
c1val   = 0.83593750000000000;	
c2val   = 18.851562500000000;	
c3val   = 18.687500000000000;	

temp = hdrIn.^nVal;
im_pq  = ((c2val*temp + c1val) ./ (1+c3val*temp)).^mVal;

% Quantize ldr image
%ldrQ = uint8( ldr*255 );

end