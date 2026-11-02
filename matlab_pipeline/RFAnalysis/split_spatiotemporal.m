% INPUT: 
% filter: 3-D filter of one neuron in one channel
% filter_opt: options used for generating the filter
%
% OUTPUTS:
% rf_spatial: snapshot of rf at latency when dist of pixel values is most skewed/deviant
% rf_temporal: temporal trace of pixels around the center
function splitrf = split_spatiotemporal(filter, filter_opt)

if filter_opt.cropped
    rfy = ceil(size(filter,2)/2);
    rfx = rfy;
else
    std_map = std(filter, 0, 3);
    maximum = max(std_map, [], 'all');
    [rfx,rfy, ~]=find(std_map==maximum);
end


%Temporal profile of 20um around center (in a guassian profile)
sigma = 20/filter_opt.px_size; %in pix
[x, y] = meshgrid(1:size(filter,2), 1:size(filter,1));
exponent = ((x-rfx).^2 + (y-rfy).^2)./(2*sigma^2);
amplitude = 1 / (sigma * sqrt(2*pi));  
center_gauss = amplitude  * exp(-exponent);
splitrf.temporal = squeeze(convn(filter, center_gauss, 'valid'))';
splitrf.temporal = splitrf.temporal/ sum(center_gauss, 'all');
splitrf.x = rfx;
splitrf.y = rfy;
splitrf.sigma = sigma;

%Spatial map at most skewed/deviant timepoint
skew = squeeze(skewness(filter(:,:,:), 0, [1,2]));
dev = squeeze(std(filter(:,:,:), 0 ,[1,2]));
[~, t] = max(abs(dev));
if t > 4 && t < numel(splitrf.temporal) - 4
    splitrf.spatial = mean(filter(:,:,t-4:t+4), 3);
else
    splitrf.spatial = squeeze(filter(:,:,t));
end
splitrf.t = t;
end

