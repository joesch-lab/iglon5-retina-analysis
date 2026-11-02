function boxplot_percentage(num1, den1, num2, den2, num3, den3, in_ylabel)
% Function to display as a boxplot percentage data (e.g. percentage of DS
% cells over the total amount of cells)

    % compute percentages
    perc_ds_mut = (num1./den1)*100;
    perc_ds_wt = (num2./den2)*100;

    has_het = ~(isempty(num3) || isempty(den3));
    if has_het
        perc_ds_het = (num3./den3)*100;
    end
    
    % Prepare data as vectors to support unequal group sizes
    if has_het
        Y = [perc_ds_mut(:); perc_ds_het(:); perc_ds_wt(:)];
        G = [repmat({'hom'}, numel(perc_ds_mut), 1); ...
             repmat({'het'}, numel(perc_ds_het), 1); ...
             repmat({'wt'},  numel(perc_ds_wt),  1)];
        positions = [1, 2, 3];
    else
        Y = [perc_ds_wt(:); perc_ds_mut(:)];
        G = [repmat({'wt'},  numel(perc_ds_wt),  1); ...
             repmat({'hom'}, numel(perc_ds_mut), 1)];
        positions = [1, 2];
    end
   
    f = figure;
    f.Position = [100 100 250 400];
    bh = boxplot(Y, G, 'BoxStyle','outline', 'Colors','k', 'Widths', 0.6);
    hold on
    set(gca,'FontSize',16);
    set(bh,'LineWidth', 2);
    ylabel(in_ylabel)

    % Add scatter points at group x positions with jitter
    if has_het
        x_scatter = [ones(numel(perc_ds_mut),1)*positions(1); ...
                     ones(numel(perc_ds_het),1)*positions(2); ...
                     ones(numel(perc_ds_wt),1)*positions(3)];
        y_scatter = [perc_ds_mut(:); perc_ds_het(:); perc_ds_wt(:)];
    else
        x_scatter = [ones(numel(perc_ds_wt),1)*positions(1); ...
                     ones(numel(perc_ds_mut),1)*positions(2)];
        y_scatter = [perc_ds_wt(:); perc_ds_mut(:)];
    end
    jitterAmount = 0.15;
    x_scatter = x_scatter + (rand(size(x_scatter))-0.5) * 2 * jitterAmount;
    scatter(x_scatter, y_scatter, 75, 'k', 'filled');
    
    % Customize axes
    ax = gca;
    ax.FontSize = 20;
    ax.Box = 'off';
    ax.LineWidth = 2;

    %% Statistical test
    % Shapiro-Wilk test for normality
    [~, p_wt] = swtest(perc_ds_wt);
    [~, p_mut] = swtest(perc_ds_mut);
    fprintf('Control normality p-value: %.4f\n', p_wt);
    fprintf('Mut normality p-value: %.4f\n', p_mut);

    if has_het
        [~, p_het] = swtest(perc_ds_het);
        fprintf('Het normality p-value: %.4f\n', p_het);
    end
    
    % Wilcoxon rank sum test
    p1 = ranksum(perc_ds_wt, perc_ds_mut);
    fprintf('Control vs Hom p-value: %.20f\n', p1);
    
    if has_het
        p2 = ranksum(perc_ds_wt, perc_ds_het);
        fprintf('Control vs Het p-value: %.40f\n', p2);
    end
end

   


