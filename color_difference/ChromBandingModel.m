classdef ChromBandingModel
    %Super class of all Spatio-chromatic CSF models
    
    properties
        sccsf = SCCSF_PostReceptContrast(); % Spatio-chromatic CSF to use
    end
    
    methods
       

        function [P, C] = pdet( obj, LMS_mean, LMS_delta ) 
            % Predict the probility of detecting a Gabour patch of certain chromatic
            % direction and amplitide
            %
            % [P, C] = camliv_colour_difference( freq, LMS_mean, LMS_delta, area, params )
            %
            % LMS_mean - LMS of the background colour (CIE2006 CMF) - as an
            %            Nx3 vector
            % LMS_delta - colour direction vector in the LMS space (LMS_peak-LMS_mean)
            % area - area in deg^2
            %
            % The method returns:
            % P - The probability of detection
            % C - Normalized detection contrast (1 when P=0.5)
                                    
            sz_pix = 740; % gradient size in pixels
            ppd = 165;  
            sz_deg = sz_pix/ppd;


            % This describes what kind of (quantized) gradient we are dealing with
            % step is the height of the gradinet in log10 units (of
            % luminance)
            step = 0.2;                        
            N = 0.4/step;
            w = sz_pix / N; % width/period

%            h = 10.^(log10(L)+0.5*step) - 10.^(log10(L)-0.5*step);  % Delta{L}

%            L_b = L + L_g;

            k = (1:10);
            
            h = obj.vec_length(LMS_delta);

            alpha = h./(k*pi);  % amplitudes in Fourier domain
            omega = k*ppd/w;    % frequencies in cpd
            
            LMS_dir = obj.vec_normalize(LMS_delta);
            
            C = zeros(length(h),1);
            for kk=1:length(k)
                [P, CB] = obj.sccsf.pdet( omega(:,kk), LMS_mean, ...
                    repmat( alpha(:,kk), [1 3]) .* LMS_dir, sz_deg.^2/1 );
                C = C + CB;
            end

            P = 1 - exp( log(0.5)*C );                   
        end
        
        function [S, LMS_delta_thr, P, C] = sensitivity( obj, LMS_mean, LMS_delta )        
            % Predict the sensitivity for a detection of a Gabour patch of certain chromatic
            % direction and amplitide. The difference between this method
            % and pdet() is that it predicts where the threshold is
            % (LMS_delta_thr) while pdet() onlt tells what is the
            % probability of detection for a given LMS_delta.
            %
            % [P, C, S, LMS_delta_thr] = camliv_colour_difference( freq, LMS_mean, LMS_delta, area, params )
            %
            % LMS_mean - LMS of the background colour (CIE2006 CMF)
            % LMS_delta - colour direction vector in the LMS space (LMS_peak-LMS_mean)
            %
            % The method returns:
            % S - Sensitivity (the inverse of cone contrast at the threshold)
            % LMS_delta_thr - vector of the same direction as LMS_delta, but with the
            %     length adjusted so that it points to the detection threshold
            % P - The probability of detection
            % C - Normalized detection contrast (1 when P=0.5)
            
            [P, C] = obj.pdet( LMS_mean, LMS_delta );

            beta = 2;
            
            LMS_delta_thr = repmat((C.^(-1/beta)), [1 3]) .* LMS_delta;
 
            S = 1./ (sqrt(sum((LMS_delta_thr ./ LMS_mean).^2, 2))/sqrt(3));            

        end
        
        
    end

    methods( Access = 'protected', Static )
        
        function M = vec_length( vec )            
            % Interval
            M = sqrt(sum( vec.^2, 2 ));
        end

        function M = vec_normalize( vec )            
            % Interval
            M = vec ./ repmat( sqrt(sum( vec.^2, 2 )), [1 3] );
        end
        
    end
end

