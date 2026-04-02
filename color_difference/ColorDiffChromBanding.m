classdef ColorDiffChromBanding < ColorDiff
    % A wrapper on the ChromBandingModel
    
   properties 
       bm;
   end

   methods
        
       function name = getName( obj )
           name = 'Chromatic banding 2020';
       end
       
       function obj = ColorDiffChromBanding()
           obj.bm = ChromBandingModel();
       end
        
       function threshold = predictThresholdForDirection(obj, xyz, xyzDir)
            
           LMS_mean = xyz2lms2006(xyz);
           LMS_delta = xyz2lms2006(xyzDir);
            
           [~, LMS_delta_thr] = obj.bm.sensitivity( LMS_mean, LMS_delta );
            %[P, C, S, LMS_delta_thr] = camliv_colour_difference( obj.frequency, LMS_mean, LMS_delta, area, params );                            
            
           threshold = LMS_delta_thr(:,1)./LMS_delta(:,1);
                        
       end
       
    end
end




