function split = batchsplit_spatiotemporal(rf)

filter = rf.filter;
filter_opt = rf.filter_opt;
filter_mean = filter - rf.bg_mean;
% filter_lum = filter_mean;
% 
% for i = 1:size(filter,1)
%     coeff = mean(rf.filter_opt(1).response(i,:),2);
%     filter_lum(i,:,:,:,:) = filter(i,:,:,:,:) - coeff*rf.bg_lum(i,:,:,:,:);
% end

% figure;
% figtitle = sgtitle("test");
c = 1;


for i = 1:size(filter,1)
    
    
    %bg_mean subtraction
    filter_n = squeeze(filter_mean(i,:,:,c,:));
    filter_n = normalize_filter(filter_n, filter_opt);
    split(i) = split_spatiotemporal(filter_n, filter_opt);
    %     subplot(3,2,3);
    %     plot_spatial(split(i), filter_opt);
    %     title("Mean response rf subtraction");
    %     subplot(3,2,4);
    %     plot_temporal(split(i), filter_opt);
    
    %     input("enter");
end

end