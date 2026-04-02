function threshold = getThreshold(metric, ct, start, dir)
%     lower = 0.0000001;
%     higher = 1;
%     noSteps = 20;
     
     xyz = ct.inv_trans(start);
     xyzDir = ct.inv_trans(start + dir) - xyz;
  
%      xyz = rgb2xyz(start, 'rec2020');
%      xyzDir = rgb2xyz(start + dir,'rec2020') - xyz;


%     func = @(scalar)(model.getColorDifferenceProbability(xyz, ct.inv_trans(start + dir*scalar)));             
%     threshold = binary_search(func, 0.5, [lower, higher], noSteps);

     threshold = metric.predictThresholdForDirection( xyz, xyzDir );
     
     scale = 1; % Enlare threshold for better visualization
     
     threshold = threshold*scale;

%     if( abs(threshold-higher)<1e-4 || abs(threshold-lower)<1e-10 )
%         warning( 'Binary search for threshold stuck at the boundary' );
%     end
end