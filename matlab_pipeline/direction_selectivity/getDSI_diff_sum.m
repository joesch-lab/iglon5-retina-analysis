function [DSIs,PDs, vecTheta, vecSum] = getDSI_diff_sum (response, Nneuron, Ndirection, angles)

    %{
        Compute DSI:
        
        Function to compute direction selectivity index based on  Feller, Tiriac
        2022.
        
        A. Tiriac, K. Bistrong, M. Pitcher, J. Tworig and M. B. Feller 
        The influence of spontaneous and visual activity on the development of direction 
        selectivity maps in mouse retina. Cell Reports, 38, 110225. 
    %}

    % init
    DSIs = nan(Nneuron,1);
    PDs = nan(Nneuron,1);
    vecTheta = nan(Nneuron,1);
    vecSum = nan(Nneuron,1);

    for ii = 1:Nneuron
    
        response_i = response(ii,:);
    
        % vectorial sum of different directions
        [x_i,y_i] = pol2cart(angles,response_i);
        vecsumX = sum(x_i);
        vecsumY = sum(y_i);
        [theta, rho] = cart2pol(vecsumX,vecsumY);
        if theta < 0
            theta = 2*pi+theta;
        end
        
        % compute preferred direction
        thr = (2*pi) / Ndirection;
        thr = (2*pi-thr)+(thr/2); %thr, threshold above which approximate to 2pi angle
        if theta > thr
            pref_idx = 1;
        else
            [~, pref_idx] = min(abs(angles-theta));
        end
        pref_dir = angles(pref_idx);
        
        % null direction: 180 deg opposite (Ndirection/2 bins)
        half = Ndirection / 2;
        null_idx = pref_idx - half;
        if null_idx < 1
            null_idx = Ndirection + null_idx;
        end
    
        %compute DSI: (dffPref-dffNull)/(dffPref+dffNull)
        dsi_i = (response_i(pref_idx)-response_i(null_idx))/(response_i(pref_idx)+response_i(null_idx));
    
        DSIs(ii,:) = dsi_i;  
        PDs(ii,:) = pref_dir;
        vecTheta(ii,1) = theta;
        vecSum(ii,1) = rho;
    
    end
end
