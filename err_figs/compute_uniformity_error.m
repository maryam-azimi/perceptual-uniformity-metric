function [E_r_rNull, samplesCT] = compute_uniformity_error(ct, metric, dirsCT, display_profile, samplesrgb, Nr, N, Ncube)

if ~strcmpi(class(ct), 'ColorTrans01Rescaler')
    ct = ColorTrans01Rescaler(ct, display_profile, false);
end

samplesXYZ = display_model(display_profile, samplesrgb);
samplesCT = ct.fw_trans(samplesXYZ);

for i = 1:Ncube
    samplesCT_rep ((i-1)*N + 1:i * N, : ) = repmat(samplesCT(i,:),[size(dirsCT,1) 1]);
end

thr = getThreshold(metric, ct, samplesCT_rep, repmat(dirsCT, [Ncube 1]));

xyz = ct.inv_trans(samplesCT_rep);
xyzDir = ct.inv_trans(samplesCT_rep + repmat(dirsCT, [Ncube 1])) - xyz;
xyz_new = xyz + xyzDir .* repmat(thr,[1 3]);
samplesCT_new = ct.fw_trans(xyz_new);
samplesCT_new(samplesCT_new<0) =0;
l_2 = ((samplesCT_new - samplesCT_rep) .^ 2);
leng = sum(l_2,2).^(1/2);
leng(leng ==0) =  min(nonzeros(leng));

sampesCT_rep_reshaped = reshape(samplesCT_rep, Nr, N, 3);

r_null = real(reshape(leng, Ncube, N));
r_null_cs = geomean(reshape(r_null, N * Ncube,1));
ratio  = log2(r_null(:,1:N)./r_null_cs);
E_r_rNull= sum(abs(ratio),2)./N;
err = ((sum(E_r_rNull)/Ncube));

end