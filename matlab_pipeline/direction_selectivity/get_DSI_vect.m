function [DSIs,PDs, vecTheta, vecSum] = get_DSI_vect(response, angles)

% Function to compute direction selectivity index based on Sabbah DSI
% version: 
% "A retinal code for motion along the gravitational and body axes" Sabbah
% et al., 2017

% Calculate preferred direction index (Sabbah DSI version)
cell_directions = response.*exp(1i*angles); %directional vectors (complex)
vec_sum = sum(cell_directions,2);    %preffered direction (complex)
DSIs = abs(vec_sum)./sum(response,2); %Sabbah DSI version
vec_DSI_normed = vec_sum./sum(response,2);
PDs = angle(vec_sum);
 
vecTheta=angle(vec_sum); 
vecSum = abs(vec_sum);

end