function saveUniquePlot(hFig, baseName)
% SAVEUNIQUEPLOT Saves a figure as .fig and .png in the 'SimResults' folder.
% If the filename exists, it appends _1, _2, etc., to ensure uniqueness.
%
% Inputs:
%   hFig     - Handle to the figure (e.g., gcf or figure(3))
%   baseName - The desired name string (e.g., 'velocity_field_plot')

    % Define the target folder name
    outputFolder = 'SimResults';

    % 1. Create the output folder if it does not exist
    if ~exist(outputFolder, 'dir')
        mkdir(outputFolder);
        fprintf('Created output folder: %s\n', outputFolder);
    end

    % 2. Initialize variables
    fileName = baseName;
    counter = 1;

    % 3. Loop to find a unique filename
    uniqueFound = false;
    while ~uniqueFound
        % Construct full paths for checking existence
        figPath = fullfile(outputFolder, [fileName, '.fig']);
        pngPath = fullfile(outputFolder, [fileName, '.png']);

        % Check if either file exists in the target folder
        if isfile(figPath) || isfile(pngPath)
            % Create new name with underscore and increment
            fileName = sprintf('%s_%d', baseName, counter);
            counter = counter + 1;
        else
            uniqueFound = true;
        end
    end

    % 4. Save the files
    try
        % Ensure the figure background is white (better for PNGs)
        % set(hFig, 'Color', 'w');
        
        % Save the editable MATLAB figure
        savefig(hFig, figPath);
        
        % Save the image (using print for better resolution - 300 DPI)
        print(hFig, pngPath, '-dpng', '-r300');
        
        fprintf('Successfully saved: %s.fig and %s.png in %s/\n', fileName, fileName, outputFolder);
    catch ME
        warning('Error saving figure to %s: %s', outputFolder, ME.message);
    end
end