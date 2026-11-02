function aligned_matrices = align_and_average_matrices(vector_u, vector_v, matrices,disp_figure,invert_center)
    % Function to align matrices based on vectors and compute their average

    % Number of matrices
    num_matrices = size(matrices,3);
    
    % Common direction to align to (positive x-axis)
    common_direction = [1; 0];
    
    % Initialize aligned matrices array
    aligned_matrices = nan(size(matrices, 1), size(matrices, 2), num_matrices);

    % Align all matrices
    for i = 1:num_matrices
        vec = [vector_u(i) vector_v(i)];
        angle = atan2(vec(2), vec(1)) - atan2(common_direction(2), common_direction(1));
        aligned_matrices(:, :, i) = imrotate(matrices(:,:,i), rad2deg(angle), 'bilinear', 'crop');
         % check if center on or off and invert data
         if invert_center(i) == 0 
             centerloc_avg = mean(matrices(48:52,48:52,i),'all');
             if centerloc_avg > 0
                 aligned_matrices(:, :, i) = aligned_matrices(:, :, i)*-1; % invert On cells
             end
         else % force inversion of center manually
             aligned_matrices(:, :, i) = aligned_matrices(:, :, i)*-1; % invert On cells          
         end
    end

% % %       %Check if alignemnt worked
%     figure;
%     tiledlayout('flow');
%     for n_i = 1:num_matrices
%         nexttile;
%         imagesc(matrices(:,:,n_i),[-0.5 0.5]);
%         hold on 
%         quiver(50.5, 50.5, vector_u(n_i), vector_v(n_i));
%         colormap(flipud(othercolor("RdBu11")));
%     end
%     
%     figure;
%     tiledlayout('flow');
%     for n_i = 1:num_matrices
%         nexttile;
%         imagesc(aligned_matrices(:,:,n_i), [-0.5 0.5]);
%         colormap(flipud(othercolor("RdBu11")));
%     end 


    
    % Compute the average matrix
    average_matrix = mean(aligned_matrices, 3);
   
    
    % Plot vectors before and after alignment - test
%     figure;
   
%     % Original vectors
%     subplot(1, 2, 1);
%     hold on;
%     for i = 1:num_matrices
%         quiver(0, 0, vector_u(i), vector_v(i), 'MaxHeadSize', 0.5, 'AutoScale', 'off');
%     end
%     title('Original Vectors');
%     axis equal;
%     xlim([-2 2]);
%     ylim([-2 2]);
%     hold off;
%     
%     % Aligned vectors
%     subplot(1, 2, 2);
%     hold on;
%     for i = 1:num_matrices
%         quiver(0, 0, common_direction(1), common_direction(2), 'k', 'MaxHeadSize', 0.5, 'AutoScale', 'off');
%     end
%     title('Aligned Vectors');
%     axis equal;
%     xlim([-2 2]);
%     ylim([-2 2]);
%     hold off;
%     
    % Display the average matrix
    mainPos = [0.3, 0.2, 0.5, 0.5]; % Main square plot
    topPos  = [0.3, 0.8, 0.40, 0.15]; % Top projection
    leftPos = [0.1, 0.2, 0.15, 0.5]; % Left projection

    if disp_figure == 1
        figure;
    
        topAx = axes('Position', topPos);
        plot(average_matrix(51,:), 'LineWidth',2, 'Color','k');
        xlim([0 100])
        ylim([-0.7 0.2])
        xlabel('x')
        ylabel('Intensity')
    
        leftAx = axes('Position', leftPos);
        plot(average_matrix(:,51),[1:101],'LineWidth',2, 'Color','k');
        xlabel('Intensity')
        ylabel('y')
        set(gca, 'XDir', 'reverse')
        xlim([-0.7 0.2])
        ylim([0 100])
    
    
        mainAx = axes('Position', mainPos);
        imagesc(average_matrix, [-0.3 0.3]);
        axis square;
        hold on 
        quiver(50.5, 50.5,common_direction(1)*2, common_direction(2)*2,10, 'k', 'AutoScale', 'on', 'LineWidth',4, 'MaxHeadSize',3);
        colormap(flipud(othercolor("RdBu11")));
        colorbar;
        title('Average Aligned RF according to PD');
        set(gca,'xtick',[])
        set(gca,'ytick',[])

    end


end