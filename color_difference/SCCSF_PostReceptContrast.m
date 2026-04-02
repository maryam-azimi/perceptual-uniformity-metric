classdef SCCSF_PostReceptContrast < SCCSF
    %SCCSF_PostReceptContrast Spatio-chromatic CSF - model based on
    %postreceptoral contrast
    %   See also the superclass docuentation. 
    
    properties
    end
    
    methods
                
        function obj = SCCSF_PostReceptContrast( fitted_par_vector_file )
            
            obj.par = obj.get_default_par();
            
            if exist( 'fitted_par_vector_file', 'var' )
                lv = load( fitted_par_vector_file );    
                obj.par = obj.param2struct( obj.par, lv.fitted_par_vector );
            end
            
        end                
        
        function name = short_name( obj )
            % A short name that could be used as a part of a file name
            name = 'post-recept-contrast';
        end
        
        function [P, C] = pdet( obj, freq, LMS_mean, LMS_delta, area )
            % Predict the probility of detecting a Gabour patch of certain chromatic
            % direction and amplitide
            %
            % [P, C] = camliv_colour_difference( freq, LMS_mean, LMS_delta, area, params )
            %
            % freq - spatial frequency in cpd
            % LMS_mean - LMS of the background colour (CIE2006 CMF)
            % LMS_delta - colour direction vector in the LMS space (LMS_peak-LMS_mean)
            % area - area in deg^2
            % params - fitted parameters
            %
            % The method returns:
            % P - The probability of detection
            % C - Normalized detection contrast (1 when P=0.5)
                    
            
            M_lms2acc = [ 1.0000    1.0000         0
                1.0000   -2.3112         0
                -1.0000   -1.0000   50.9875 ];

            %M_lms2acc(1,:) = M_lms2acc(1,:) + obj.par.lum_intrusion * M_lms2acc(3,:);

            ACC_mean = abs(LMS_mean * M_lms2acc');
            ACC_delta = LMS_delta * M_lms2acc';

            alpha = 0;
            %alpha = obj.par.alpha; %2/3;

            C_A = abs(ACC_delta(:,1))./ACC_mean(:,1);
            C_R = abs(ACC_delta(:,2))./(alpha*ACC_mean(:,2) + (1-alpha)*ACC_mean(:,1));
            C_Y = abs(ACC_delta(:,3))./(alpha*ACC_mean(:,3) + (1-alpha)*ACC_mean(:,1));

            beta = 2;
            %beta = obj.par.beta;

            C_A_n = C_A.*obj.csf_freq_size_lum( freq, area, 1, ACC_mean(:,1) );
            C_R_n = C_R.*obj.csf_freq_size_lum( freq, area, 2, ACC_mean(:,1) );
            C_Y_n = C_Y.*obj.csf_freq_size_lum( freq, area, 3, ACC_mean(:,1) );

            C_thr = 1.^beta;

            C = (C_A_n.^beta + C_R_n.^beta + C_Y_n.^beta)/C_thr;

            P = 1 - exp( log(0.5)*C );
            
        end

        function [S, LMS_delta_thr, P, C] = sensitivity( obj, freq, LMS_mean, LMS_delta, area )
            % Predict the sensitivity for a detection of a Gabour patch of certain chromatic
            % direction and amplitide. The difference between this method
            % and pdet() is that it predicts where the threshold is
            % (LMS_delta_thr) while pdet() onlt tells what is the
            % probability of detection for a given LMS_delta. 
            %
            % [P, C, S, LMS_delta_thr] = camliv_colour_difference( freq, LMS_mean, LMS_delta, area, params )
            %
            % freq - spatial frequency in cpd
            % LMS_mean - LMS of the background colour (CIE2006 CMF)
            % LMS_delta - colour direction vector in the LMS space (LMS_peak-LMS_mean)
            % area - area in deg^2
            % params - fitted parameters
            %
            % The method returns:
            % S - Sensitivity (the inverse of cone contrast at the threshold)
            % LMS_delta_thr - vector of the same direction as LMS_delta, but with the
            %     length adjusted so that it points to the detection threshold
            % P - The probability of detection
            % C - Normalized detection contrast (1 when P=0.5)

            [P, C] = obj.pdet( freq, LMS_mean, LMS_delta, area );

            beta = 2;
            
            LMS_delta_thr = repmat((C.^(-1/beta)), [1 3]) .* LMS_delta;
 
            S = 1./ (sqrt(sum((LMS_delta_thr ./ LMS_mean).^2, 2))/sqrt(3));
            
        end

        function print( obj )
            % Print model parameters in a human-readable format
            
            display( obj.par );
            for cc=1:3
                display( obj.par.cm(cc) );
            end

        end

        function S = csf_freq_size_lum( obj, freq, area, color_dir, lum )
            % Internal. Do not call from outside the object.
            % A nested CSF as a function of luminance

            N = max( [length(freq) length(area) length(color_dir) length(lum)] );

            assert( length(freq)==1 || all( size(freq)==[N 1] ) );
            assert( length(area)==1 || all( size(area)==[N 1] ) );
            assert( length(color_dir)==1 || all( size(color_dir)==[N 1] ) );
            assert( length(lum)==1 || all( size(lum)==[N 1] ) );

            Nl = length(lum);
            S_max = zeros(Nl,1);
            f_max = zeros(Nl,1);
            bw = zeros(Nl,1);
            gamma = zeros(Nl,1);
            %eta = zeros(Nl,1);

            if length(color_dir)==1 && Nl>1
                color_dir = ones(Nl,1)*color_dir;
            end

            for cc=1:3
                ss = (color_dir == cc);
                S_max(ss) = obj.get_lum_dep( obj.par.cm(cc).S_max, lum(ss) );
                f_max(ss) = obj.get_lum_dep( obj.par.cm(cc).f_max, lum(ss) );
                bw(ss) = obj.get_lum_dep( obj.par.cm(cc).bw, lum(ss) );
                gamma(ss) = obj.get_lum_dep( obj.par.cm(cc).gamma, lum(ss) );
                %    eta(ss) = obj.get_lum_dep( p.cm(cc).eta, lum(ss) );
            end

            S = obj.csf_freq_size( freq, area, color_dir, S_max, f_max, bw, gamma );

        end
        
        function S = csf_freq_size( obj, freq, area, color_dir, S_max, f_max, bw, gamma )
            % log-parabola + Rovamo's stimulus size model

            % The stimulus size model from the paper:
            %
            % Rovamo, J., Luntinen, O., & N�s�nen, R. (1993).
            % Modelling the dependence of contrast sensitivity on grating area and spatial frequency.
            % Vision Research, 33(18), 2773�2788.
            %
            % Equation on the page 2784, one after (25)

            S_peak = S_max ./ 10.^( (log10(freq) - log10(f_max)).^2./(0.5*2.^bw) );

            % low-pass for chromatic channels
            ss = (freq<f_max) & (color_dir>1);
            if length(S_max)>1
                S_peak(ss) = S_max(ss);
            else
                S_peak(ss) = S_max;
            end

            %Ac_prime_tab = [114 40 40];

            %Ac_prime = 114; %TODO: Ac_prime_tab(color_dir);

            Ac_prime = zeros(length(color_dir),1);
            for cc=1:3
                ss = (color_dir == cc);
                Ac_prime(ss) = obj.par.cm(cc).Ac_prime;
            end

            f0 = 0.65;

            k = Ac_prime + area.*f0;

            %S = S_peak .* sqrt( area.*freq.^gamma ./ (k + area.*freq.^gamma) );
            S = S_peak .* sqrt( area.^gamma.*freq.^2 ./ (k + area.^gamma.*freq.^2) );
            %S = S_peak .* sqrt( area.^gamma.*freq.^eta ./ (k + area.^gamma.*freq.^eta) );

        end
        
                
        
    end
    
    
    methods( Static )
        
        function p = get_default_par()

            p = SCCSF.get_dataset_par();
            
            p.cm(1).S_max = [3123.01173680577 31.064593223655 0.251993319162428 213061.288773932 0.0294747321936934];                        
            p.cm(2).S_max = [2726.60015818871 17.0182331208794 0.480269453856863];
            p.cm(3).S_max = [67868.4562332242 26.8474754748427 0.459571605020107];
                        
            p.cm(1).f_max = [1.8674698827803 389.22853886803 0.18886861057325];            
            p.cm(2).f_max = 0.016038486039446;
            p.cm(3).f_max = 1.32339062779459e-07;
            
           
            p.cm(1).bw = 0.883049122247694;
            p.cm(2).bw = 3.41440910459607;
            p.cm(3).bw = 4.95643710408165;
            
            p.cm(1).gamma = 1.23223086522932;
            p.cm(2).gamma = 1.42100104176986;
            p.cm(3).gamma = 1.27436647125633;
            
            p.cm(1).Ac_prime = 78.915175908204;
            p.cm(2).Ac_prime = 15.0500667472639;
            p.cm(3).Ac_prime = 3.26772937110015;
            
            %p.cm(1).eta = 2;
            %p.cm(2).eta = 2;
            %p.cm(3).eta = 2;
            
            %p.t1 = 1;
            %p.t2 = 1;
            
            %p.lum_intrusion = 0.5;
            %p.beta = 2;
            %p.alpha = 2/3;                                    
            
        end
        
    end
end

