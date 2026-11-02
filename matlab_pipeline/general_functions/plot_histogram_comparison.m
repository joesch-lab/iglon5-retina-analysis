function [h,p, count] =  plot_histogram_comparison(data1, data2, data3, name_indexes, binWidth, colors)

% Function for plotting comparisons of distributions of indexes (e.g. DSI
% indexes or OOI indexes or OS indexes)
%
% data1; array of concatenated indexes for condition 1 - wt
% data2: array of concatenated indexes for condition 2 - mut
% data3: array of concatenated indexes for condition 3 - het, if not
% applicable pass [];
% binWidth: width of bins
% name_indexes: string of name of the indexes
% colors: cell array of hex color codes (e.g., {'#000000', '#FF0000', '#0000FF'})
%         if not provided, defaults to black and red
% 
% Output:
%   h       - Test result (1 if the test rejects the null hypothesis at the 5% significance level)
%   p       - P-value of the test

    if nargin < 5
        binWidth = 0.02; 
    end
    
    if nargin < 6
        colors = {'#000000', '#900000', '#0000FF'}; % Default: black, red, blue
    end

    if isempty(data3)

        % violin plot
        figure('Position',[100 200 500 1000]);
        % Combine data into one matrix and create a grouping variable
        allData = [data1(:); data2(:)];
        group = [repmat({'wt'}, length(data1), 1); repmat({'mut'}, length(data2), 1)];
        
        % Convert hex colors to RGB for violin plot
        color1_rgb = sscanf(colors{1}(2:end), '%2x%2x%2x', [1 3]) / 255;
        color2_rgb = sscanf(colors{2}(2:end), '%2x%2x%2x', [1 3]) / 255;
        
        % Plot violin
        v = violinplot(allData, group, 'ShowMean', false, 'ViolinColor', [color1_rgb; color2_rgb],'GroupOrder', {'wt', 'mut'}); 
            
        for i = 1:length(v)
        v(i).ScatterPlot.SizeData = 100;  
        end

        %set(gca,'YScale','log')
        % Customize axes
        ylim([0, 0.15])
        ax = gca;
        ax.FontSize = 20;
        ax.Box = 'off';
        ax.LineWidth = 2;
        %ax.YScale = 'log'; 
        
        title('Violin Plot of Distributions');
        ylabel(name_indexes);

        % Create figure for histogram
        figure;
        hold on;
        histogram(data1,'BinWidth', binWidth, 'Normalization', 'probability', 'DisplayStyle', 'bar', 'LineWidth', 2,'FaceAlpha',0.1, 'FaceColor',colors{1});
        histogram(data2, 'BinWidth', binWidth, 'Normalization', 'probability', 'DisplayStyle', 'bar', 'LineWidth', 2,'FaceAlpha',0.1, 'FaceColor',colors{2});
       
        [values1, edges1] = histcounts(data1, 'Normalization', 'probability','BinWidth',binWidth);
        centers = (edges1(1:end-1)+edges1(2:end))/2;
        plot(centers, values1, 'Color', colors{1}, 'LineWidth',3)
        hold on
        [values2, edges2] = histcounts(data2, 'Normalization', 'probability','BinWidth',binWidth);
        centers = (edges2(1:end-1)+edges2(2:end))/2;
        plot(centers, values2, 'Color', colors{2}, 'LineWidth',3)
        hold off;
        
        xlim([15,30]);
        ax=gca;
        ax.FontSize = 20;
        ax.Box = 'off';
        ax.LineWidth = 2;
    
        % Labels and legends
        title('Overlayed Probability Density Functions');
        xlabel(name_indexes);
        ylabel('probability');
        legend('wt', 'mut', 'Location', 'Best');
    
        % Conduct the Two-sample Kolmogorov-Smirnov test
        [h, p] = kstest2(data1, data2);
    
        % Display test results
        disp(['P-value of KS-test: ', num2str(p)]);
        if h == 0
            disp('The test accepts the null hypothesis that the distributions are the same.');
        else
            disp('The test rejects the null hypothesis that the distributions are the same.');
        end

         % --- Add CDF Plot ---
        figure;
        [values, edges] = histcounts(data1, 'Normalization', 'cdf','BinWidth',binWidth);
        centers = (edges(1:end-1)+edges(2:end))/2;
        plot(centers, values, 'Color', colors{1}, 'LineWidth',3)
        hold on
        [values, edges] = histcounts(data2, 'Normalization', 'cdf','BinWidth',binWidth);
        centers = (edges(1:end-1)+edges(2:end))/2;
        plot(centers, values, 'Color', colors{2}, 'LineWidth',3)
        xlabel('DSI')
        ylabel('cdf')
        % Customize axes
        ax = gca;
        ax.FontSize = 20;
        ax.Box = 'off';
        ax.LineWidth = 2;



    else
        % Create figure for histogram
        figure;
        hold on;
        histogram(data1,'BinWidth', binWidth, 'Normalization', 'pdf', 'DisplayStyle', 'bar', 'LineWidth', 2,'FaceAlpha',0.1, 'FaceColor',colors{1}, 'EdgeColor', 'none');
        histogram(data2, 'BinWidth', binWidth, 'Normalization', 'pdf', 'DisplayStyle', 'bar', 'LineWidth', 2,'FaceAlpha',0.1, 'FaceColor',colors{2}, 'EdgeColor', 'none');
        histogram(data3, 'BinWidth', binWidth, 'Normalization', 'pdf', 'DisplayStyle', 'bar', 'LineWidth', 2,'FaceAlpha',0.1, 'FaceColor',colors{3}, 'EdgeColor', 'none');
        

        [values1, edges1] = histcounts(data1, 'Normalization', 'pdf','BinWidth',binWidth);
        centers = (edges1(1:end-1)+edges1(2:end))/2;
        plot(centers, values1, 'Color', colors{1}, 'LineWidth',3)
        hold on
        [values2, edges2] = histcounts(data2, 'Normalization', 'pdf','BinWidth',binWidth);
        centers = (edges2(1:end-1)+edges2(2:end))/2;
        plot(centers, values2, 'Color', colors{2}, 'LineWidth',3)
        
        [values3, edges3] = histcounts(data3, 'Normalization', 'pdf','BinWidth',binWidth);
        centers = (edges3(1:end-1)+edges3(2:end))/2;
        plot(centers, values3, 'Color', colors{3}, 'LineWidth',3)
        hold off;
    
        ax=gca;
        ax.FontSize = 20;
        ax.Box = 'off';
        ax.LineWidth = 2;
    
        % Labels and legends
        title('Overlayed Probability Density Functions');
        xlabel(name_indexes);
        ylabel('pdf');
        legend('wt', 'mut','het', 'Location', 'Best');

        % save values and edges in struct
        count = struct();
        count.val1 = values1;
        count.edg1 = edges1;
        count.val2 = values2;
        count.edg2 = edges2;
        count.val3 = values3;
        count.edg3 = edges3;
    
        % Conduct the Two-sample Kolmogorov-Smirnov test
        [h, p] = kstest2(data1, data2);
    
        % Display test results
        disp('Comparison wt hom')
        disp(['P-value of KS-test: ', num2str(p)]);
        if h == 0
            disp('The test accepts the null hypothesis that the distributions are the same.');
        else
            disp('The test rejects the null hypothesis that the distributions are the same.');
        end

         % Conduct the Two-sample Kolmogorov-Smirnov test
        [h, p] = kstest2(data1, data3);
    
        % Display test results
        disp('Comparison wt het')
        disp(['P-value of KS-test: ', num2str(p)]);
        if h == 0
            disp('The test accepts the null hypothesis that the distributions are the same.');
        else
            disp('The test rejects the null hypothesis that the distributions are the same.');
        end

         % Conduct the Two-sample Kolmogorov-Smirnov test
        [h, p] = kstest2(data3, data2);
    
        % Display test results
        disp('Comparison het hom')
        disp(['P-value of KS-test: ', num2str(p)]);
        if h == 0
            disp('The test accepts the null hypothesis that the distributions are the same.');
        else
            disp('The test rejects the null hypothesis that the distributions are the same.');
        end

        % create figure for 3 hist one on top of the other

        figure;
        subplot(3,1,1);
        histogram(data1,'BinWidth', binWidth, 'Normalization', 'probability', 'DisplayStyle', 'bar', 'LineWidth', 2, 'FaceColor',colors{1}, 'EdgeColor', colors{1},'FaceAlpha',0.2);
        title('wt');
        xlabel('DSI');
        ylabel('percentage of cells');
        ax=gca;
        ax.FontSize = 15;
        ax.Box = 'off';
        ax.LineWidth = 2;

        subplot(3,1,2);
        histogram(data2,'BinWidth', binWidth, 'Normalization', 'probability', 'DisplayStyle', 'bar', 'LineWidth', 2, 'FaceColor',colors{2}, 'EdgeColor', colors{2},'FaceAlpha',0.2);
        title('hom');
        xlabel('DSI');
        ylabel('percentage of cells');
        ax=gca;
        ax.FontSize = 15;
        ax.Box = 'off';
        ax.LineWidth = 2;

        subplot(3,1,3);
        histogram(data3,'BinWidth', binWidth, 'Normalization', 'probability', 'DisplayStyle', 'bar', 'LineWidth', 2, 'FaceColor',colors{3}, 'EdgeColor', colors{3}, 'FaceAlpha',0.2);
        title('het');
        xlabel('DSI');
        ylabel('percentage of cells');
        ax=gca;
        ax.FontSize = 15;
        ax.Box = 'off';
        ax.LineWidth = 2;

        axes_handles = findall(gcf, 'type', 'axes');
        linkaxes(axes_handles, 'xy'); % Link x and y axes for all subplots
        ax=gca;
        ax.FontSize = 15;
        ax.Box = 'off';
        ax.LineWidth = 2;



    
    end

end


