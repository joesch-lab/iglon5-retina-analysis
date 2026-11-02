function saveAllFiguresToPDF(pdfFilename)
    % saveAllFiguresToPDF Save all open figures to a single PDF file.
    %
    % saveAllFiguresToPDF(pdfFilename)
    %
    % Inputs:
    %   pdfFilename - The name of the output PDF file (e.g., 'figures.pdf')

    % Uses https://ch.mathworks.com/matlabcentral/fileexchange/23629-export_fig

    % Get handles to all open figures
    figHandles = findall(0, 'Type', 'figure');
    
    if isempty(figHandles)
        disp('No open figures to save.');
        return;
    end

     % Save first figure
     export_fig(pdfFilename, '-pdf', figHandles(1))
     
     % Loop through figures 2:end
     for i = 2:numel(figHandles)
         export_fig(pdfFilename, '-pdf', figHandles(i), '-append')
     end
end


