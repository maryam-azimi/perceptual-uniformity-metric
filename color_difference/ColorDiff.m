classdef ColorDiff
   
   methods( Abstract )
        threshold = predictThresholdForDirection(obj, xyz, xyzDir)       
        
        name = getName( obj )
   end
        
end