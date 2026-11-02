function [on_cells, on_off_cells, off_cells] = classify_cells(movmedian_data, peaks, loc_peaks, aligned_activity)
    
    % This function iterate through cell activity and classify cells as ON, OFF
    % or not clear.

    numCells = size(movmedian_data, 1); 
    on_cells = [];
    on_off_cells = [];
    off_cells = [];
    
    cellIndex = 1; % Start with the first cell

    figure; % Create only one figure
    set(gcf, 'Position', [10, 300, 1000, 400]);
    set(gcf, 'KeyPressFcn', @keyPress); % Set up key press function
    
    plot_peak_data(cellIndex); % Initial plot of the first cell

    function plot_peak_data(index)
        subplot(1, 5, 1)
        plot(movmedian_data(index, :), 'b', 'LineWidth', 2);
        hold on;
        plot(loc_peaks{index, 1}, peaks{index, 1}, '*r', 'MarkerSize', 15);
        hold off;
        xlabel('frames');
        ylabel('dF/F');
        title('Peaks of average response');

        subplot(1, 5, [2:5])
        plot(movmedian(aligned_activity(index, :), 3), 'LineWidth',2)
        xlabel('frames');
        ylabel('dF/F');
        title(['Cell ' num2str(index)]);
    end

    function keyPress(src, event)
        switch event.Key
            case '1' % ON cells
                disp(['Cell ' num2str(cellIndex) ' is ON']);
                classify_and_move_on(1);
            case '2' % ON-OFF cells
                disp(['Cell ' num2str(cellIndex) ' is ON-OFF']);
                classify_and_move_on(2);
            case '3' % mostly OFF cells
                disp(['Cell ' num2str(cellIndex) ' is mostly OFF']);
                classify_and_move_on(3);
            case '4' % Unclear
                disp(['Cell ' num2str(cellIndex) ' is UNCLEAR']);
                classify_and_move_on(4);
            otherwise
                disp('Press 1 for ON, 2 for ON-OFF, 3 for UNCLEAR.');
        end
    end

    function classify_and_move_on(classification)
        % Store or process classification
        if classification == 1 % ON cells
            on_cells = [on_cells, cellIndex];
        elseif classification == 2 % ON-OFF cells
            on_off_cells = [on_off_cells, cellIndex];
        elseif classification == 3 % mostly OFF cells
            off_cells = [off_cells, cellIndex];
        end

        % Move to the next cell
        cellIndex = cellIndex + 1;
        if cellIndex > numCells
            close(gcf); % Close the figure once all cells are classified
            disp('All cells classified.');
        else
            plot_peak_data(cellIndex);
        end
    end

    uiwait(gcf); % Wait for the figure to close before returning to prevent premature output
end
