function rf = cropBG(rf)

filter_opt = rf.filter_opt;
for i = 1:size(rf.rf_pos)
    
    
    bg_lum = rf.bg_lum;
    bg_mean = rf.bg_mean;
    
    x = rf.rf_pos(i,1);
    y = rf.rf_pos(i,2);
    
    sizes = size(bg_lum);
    sizes = sizes(2:5);
    
    out.bg_lum(i,:,:,:,:) = crop_filter(reshape(bg_lum, sizes), filter_opt.rf_size, [x y]);
    out.bg_mean(i,:,:,:,:) = crop_filter(reshape(bg_mean, sizes), filter_opt.rf_size, [x y]);
end
    
rf.bg_lum = []; rf.bg_lum = out.bg_lum;
rf.bg_mean = []; rf.bg_mean = out.bg_mean;
end
    

function cropped_filter = crop_filter(filter_n, rf_size, rf_pos)
% filter_n - filter of one neuron, x*y*channel*latency
% rf_size - required size of cropped filter in pixels. Must be odd, else returned
%            filter will be of size rf_size + 1;
% cropped_filter - crop centered on most active (deviant) pixel of filter,
%            with rf_size/2 padding in x and y.

if mod(rf_size,2) == 0; rf_size = rf_size + 1; end;

cropped_filter = zeros(rf_size, rf_size, size(filter_n,3), size(filter_n, 4));

% [mix, miy, mic] = ind2sub(size(std_map), mil);
% rf_pos = [mix, miy, mic];

mix = rf_pos(1);
miy = rf_pos(2);


for c = 1:size(filter_n, 3)
    %TODO: maybe pad with mean of each latency
    filter_padded = padarray(filter_n, [floor(rf_size/2), floor(rf_size/2)],mean(filter_n(:,:,c,:),'all'), 'both');
    cropped_filter(:,:,c,:) = filter_padded(mix:mix+rf_size-1,miy:miy+rf_size-1, c, :);
end

end
