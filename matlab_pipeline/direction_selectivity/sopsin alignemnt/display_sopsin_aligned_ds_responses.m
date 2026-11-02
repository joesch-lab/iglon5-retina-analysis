% display_aligned DS responses

clear;

path_wt = '<DATA_ROOT>/thy1jrgeco8.5/ds/grouped_data/ds_thy1jrgeco8_5_ctr.mat';
dsi_wt = '<DATA_ROOT>/thy1jrgeco8.5/dsi/grouped_data/all_dsi_Thy1JRGECO8_5.mat';


path_hom = '<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/ds/grouped_data/all_ds_IGLON5_hom.mat';
dsi_hom = '<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/dsi/grouped_data/all_dsi_IGLON5_hom.mat';

% %      
load(path_wt)
dsi = load(dsi_wt).data;


% % 
% load(path_hom)
% dsi = load(dsi_hom).data;


%%
x = [];
y = [];
x_all = [];
y_all = [];
u = [];
v = [];
idx_FOV = [];
vect_sum = [];
DSi_all = [];
cell_activity = [];
FOV_idx_all = [];

idx_ON_OFF = [];
idxs_ON = [];

% Initialize the offset
offset = 0;

figure;
for dd = 1:size(data,1)
   ds = data(dd);
   dsi_i = dsi(dd);

   if ~isempty(ds.alignment)
        scatter(ds.alignment.x, ds.alignment.y, 'b' ,'filled')
        hold on
        scatter(ds.alignment.x(dsi_i.idx_above_thr), ds.alignment.y(dsi_i.idx_above_thr), 'r' ,'filled')
        scatter(0,0,'k', 'filled')
        quiver(ds.alignment.x(dsi_i.idx_above_thr), ds.alignment.y(dsi_i.idx_above_thr), -1*ds.alignment.u_Aligned_ds,-1*ds.alignment.v_Aligned_ds,0.25, "LineWidth",2, 'Color','k');
        cc = dsi_i.cell_activity(dsi_i.idx_above_thr,:); 
        if size(cc,2) < 960
            diff = 960 - size(cc,2);
            cc = cat(2, cc, zeros(size(cc,1), diff));
        end
            
        x = [x; ds.alignment.x(dsi_i.idx_above_thr)];
        y = [y; ds.alignment.y(dsi_i.idx_above_thr)];
        x_all = [x_all; ds.alignment.x];
        y_all = [y_all; ds.alignment.y];
        u = [u; ds.alignment.u_Aligned_ds];
        v = [v; ds.alignment.v_Aligned_ds];
        idx_FOV = [idx_FOV; size(ds.centroids(dsi_i.idx_above_thr),1)];
        FOV_idx_all = [FOV_idx_all; size(ds.centroids,1)];
        vect_sum = [vect_sum; dsi_i.vecSum(dsi_i.idx_above_thr)];
        DSi_all = [DSi_all; dsi_i.DSIs(dsi_i.idx_above_thr)];
        cell_activity = [cell_activity; cc];
% 
%         % get on and off cells
        ons = dsi_i.aligned_ds.on_idxs;
        onoffs = dsi_i.aligned_ds.on_off_idxs;

        % get size idx above thr
        rec_lenght = size(dsi_i.idx_above_thr,1);

        idx_ON_OFF = [idx_ON_OFF, (onoffs+offset)];
        idxs_ON = [idxs_ON, (ons+offset)];
      

        % Update the offset
        offset = offset + rec_lenght;

   end
   xline(0)
yline(0)
legend('all cells', 'DS cels', 'optic nerve')
set(gca,'Ydir','reverse')



end


% data_hom = struct;
% data_hom.u = u;
% data_hom.v = v;
% data_hom.x = x;
% data_hom.y = y;
% data_hom.on_off_idx  = idx_ON_OFF;
% data_hom.on_idx  = idxs_ON;
% data_hom.FOV_idx  = idx_FOV;
% data_hom.DSI_val = DSi_all;
% data_hom.cell_activity = cell_activity;
% data_hom.x_all = x_all;
% data_hom.y_all = y_all;
% data_hom.FOV_idx_all = FOV_idx_all;



data_wt = struct;
data_wt.u = u;
data_wt.v = v;
data_wt.x = x;
data_wt.y = y;
data_wt.on_off_idx  = idx_ON_OFF;
data_wt.on_idx  = idxs_ON;
data_wt.FOV_idx  = idx_FOV;
data_wt.DSI_val = DSi_all;
data_wt.cell_activity = cell_activity;
data_wt.x_all = x_all;
data_wt.y_all = y_all;
data_wt.FOV_idx_all = FOV_idx_all;

%% display all in one

theta = atan2(v,  u); % Angle in radians
r = sqrt( u.^2 + v.^2); % Magnitude

r = DSi_all;


% % Number idx to randomly permute
% numIndices = 400;
% 
% % Generate a random permutation of indices
% randomIndices = randperm(size(theta, 1), numIndices);

% Subset of theta and r based on random indices
thetaSubset = theta; %theta(randomIndices);
rSubset = r; %r(randomIndices);


   
figure;
for ii = 1:size(thetaSubset,1)
    polarplot([0, thetaSubset(ii)],[0 rSubset(ii)], 'Color', [0, 0, 0, 0.3], 'LineWidth',2);
    hold on
end
hold off  
rlim([0 1])


figure;
polarhistogram(theta, 18, 'Normalization', 'probability', 'FaceColor','k');


%% display only ON - OFF and ON


% Subset of theta and r based on random indices
thetaSubset = theta(idx_ON_OFF);
rSubset = r(idx_ON_OFF);


   
figure;
for ii = 1:size(thetaSubset,1)
    polarplot([0, thetaSubset(ii)],[0 rSubset(ii)], 'Color', [0, 0, 0, 0.3], 'LineWidth',2);
    hold on
end
hold off       


figure;
polarhistogram(theta, 23, 'Normalization', 'probability', 'FaceColor','k');


% Subset of theta and r based on random indices
thetaSubset = theta(idxs_ON);
rSubset = r(idxs_ON);


   
figure;
for ii = 1:size(thetaSubset,1)
    polarplot([0, thetaSubset(ii)],[0 rSubset(ii)], 'Color', [0, 0, 0, 0.3], 'LineWidth',2);
    hold on
end
hold off       


figure;
polarhistogram(theta, 23, 'Normalization', 'probability', 'FaceColor','k');





%% display spitting by FOV

% wt_FOV = [5,3,3,2,1]; % this het % tells you how many FOVs for each retina - in this case 5 retinas - change manually!!!
% wt_FOV = [1,2,3,3,3,2,1]; % thi wt
wt_FOV = [3,3,3,2,1,2,1,2,3,2]; % this hom

idx_retina = []; %how many neuron per retina

start_idx = 1;
for ii = wt_FOV
    idx_retina = [idx_retina; sum(idx_FOV(start_idx:start_idx + ii - 1))];
    start_idx = start_idx + ii;
end

% convert in index array
idx_arr_ret = [];
ss = 1;
for ii = 1:size(idx_retina,1)
    nn = idx_retina(ii);
    for jj = 1:nn
        idx_arr_ret = [idx_arr_ret; ss];
    end
    ss = ss + 1;
end
   
figure;
tiledlayout('flow')

for jj = 1: max(idx_arr_ret)
    neu_idx = find(idx_arr_ret == jj);
    nexttile
    for ii = 1:size(neu_idx,1)
        idx = neu_idx(ii);
    polarplot([0, theta(idx)],[0 r(idx)], 'Color', [0, 0, 0, 0.3], 'LineWidth',2);
    hold on
    end
    hold off 

end

figure;
tiledlayout('flow')
for jj = 1: max(idx_arr_ret)
    neu_idx = find(idx_arr_ret == jj);
    nexttile
    polarhistogram(theta(neu_idx), 25, 'Normalization', 'probability', 'FaceColor','k');
   
end

            
%% Display by splitting in quadrant

figure;
hold on;
axis equal;

% store quadrant data
quad1_theta = []; quad1_r = [];
quad2_theta = []; quad2_r = [];
quad3_theta = []; quad3_r = [];
quad4_theta = []; quad4_r = [];


for ii = 1:size(theta, 1)
 
    if x(ii) > 0 && y(ii) > 0
        % QI
        quad1_theta = [quad1_theta; theta(ii)];
        quad1_r = [quad1_r; r(ii)];
    elseif x(ii) < 0 && y(ii) > 0
        % QII
        quad2_theta = [quad2_theta; theta(ii)];
        quad2_r = [quad2_r; r(ii)];
    elseif x(ii) < 0 && y(ii) < 0
        % QIII
        quad3_theta = [quad3_theta; theta(ii)];
        quad3_r = [quad3_r; r(ii)];
    elseif x(ii) > 0 && y(ii) < 0
        % QIV
        quad4_theta = [quad4_theta; theta(ii)];
        quad4_r = [quad4_r; r(ii)];
    end
end

% Plot each quadrant in a subplot
% DT
subplot(2, 2, 1);
for jj = 1:size(quad1_theta)
 polarplot([0, quad1_theta(jj)],[0 quad1_r(jj)], 'Color', [0, 0, 0, 0.5], 'LineWidth',2);
 hold on
title('VT');
end

% DN
subplot(2, 2, 2);
for jj = 1:size(quad2_theta)
 polarplot([0, quad2_theta(jj)],[0 quad2_r(jj)], 'Color', [0, 0, 0, 0.5], 'LineWidth',2);
 hold on
title('VN');
end


% VN
subplot(2, 2, 3);
for jj = 1:size(quad3_theta)
 polarplot([0, quad3_theta(jj)],[0 quad3_r(jj)], 'Color', [0, 0, 0, 0.5], 'LineWidth',2);
 hold on
title('DN');
end

% VT
subplot(2, 2, 4);
for jj = 1:size(quad4_theta)
 polarplot([0, quad4_theta(jj)],[0 quad4_r(jj)], 'Color', [0, 0, 0, 0.5], 'LineWidth',2);
 hold on
title('DT');
end;


%% display quadrants as polarhistogram

figure;

subplot(2, 2, 1);
polarhistogram(quad1_theta, 18, 'Normalization', 'probability', 'FaceColor','k');
title('VT');

subplot(2, 2, 2);
polarhistogram(quad2_theta, 18, 'Normalization', 'probability', 'FaceColor','k');
title('VN');

subplot(2, 2, 3);
polarhistogram(quad3_theta, 18, 'Normalization', 'probability', 'FaceColor','k');
title('DN');

subplot(2, 2, 4);
polarhistogram(quad4_theta, 18, 'Normalization', 'probability', 'FaceColor','k');
title('DT');


%%
% Bin edges for x and y (e.g., divide space into 10x10 grid)
% fixed param
min_x = -3000;
max_x = 4000;
min_y = -3000;
max_y = 3000;

num_bins = 5;
x_edges = linspace(min_x, max_x, num_bins + 1);
y_edges = linspace(min_y, max_y, num_bins + 1);


figure;
scatter(x,y,'filled','r')
hold on
scatter(0,0, 'k', 'filled', 'LineWidth',2)
xline(x_edges, 'k')
yline(y_edges, 'k')
set(gca,'Ydir','reverse')


% figure polar hist
figure;
hold on;
axis equal;

bin_idx = 1; % To track subplot index
for col = 1:num_bins
    for row = 1:num_bins
        % Logical mask for neurons within the current bin
        in_bin = x >= x_edges(col) & x < x_edges(col + 1) & ...
                 y >= y_edges(row) & y < y_edges(row + 1);
        
        % Get angles of vectors in the bin
        angles = atan2(v(in_bin), u(in_bin)); % Compute angles in radians
        
        % Calculate subplot index for column-major order
        bin_idx = (row - 1) * num_bins + col;
        
        % Create a polar histogram if there are vectors in the bin
        if ~isempty(angles)
            subplot(num_bins, num_bins, bin_idx);
            polarhistogram(angles, 18, 'Normalization', 'probability', 'FaceColor','k'); % 18 bins in polar plot
            title(sprintf('Bin (%d, %d)', col, row));
        end
    end
end


%%
% figure 
figure;
hold on;
axis equal;

bin_idx = 1; % To track subplot index
for col = 1:num_bins
    for row = 1:num_bins
        % Logical mask for neurons within the current bin
        in_bin = x >= x_edges(col) & x < x_edges(col + 1) & ...
                 y >= y_edges(row) & y < y_edges(row + 1);
   
        
        % Calculate subplot index for column-major order
        bin_idx = (row - 1) * num_bins + col;

        % Calculate polar coordinates
        theta = atan2(v(in_bin),  u(in_bin)); % Angle in radians
        r = sqrt( u(in_bin).^2 + v(in_bin).^2); % Magnitude
     
        % Create a polar histogram if there are vectors in the bin
        if ~isempty(theta)
            subplot(num_bins, num_bins, bin_idx);
            for ii =1 :size(theta,1)
             polarplot([0, theta(ii)],[0 r(ii)], 'k-', 'LineWidth',2);
             hold on
            end
            title(sprintf('Bin (%d, %d)', col, row));
        end
    end
end










