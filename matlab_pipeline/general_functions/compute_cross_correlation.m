function [aligned_data,lags] = compute_cross_correlation(in_signal,reference, sizeData)
%{
Function to compute cross correlation between an input signal and a
reference signal. 
INPUTS:
in_signal : signal to use 
refrence: reference rignal to compute xcross - for directions it can be the
preferred direction
sizeData: can be for example number of directions, it is used in the for
loop to understand through how many data you must iterate 

OUTPUT:

%}
lags = zeros(sizeData, 1);  % to store the lags for each direction
aligned_data = zeros(size(in_signal));

% Loop through each size
for dir = 1:sizeData
    % Get the current signal from each size
    current_signal = in_signal(dir, :);

    % Compute cross-correlation
    [c, lagsTemp] = xcorr(current_signal, reference, 'coeff');

    % Find the lag with the maximum correlation
    [~, I] = max(abs(c));
    bestLag = lagsTemp(I);
    
    % Store the best lag
    lags(dir) = bestLag;
    
    % Align the data according to the best lag
    if bestLag < 0
        % Shift right
        aligned_data(dir, :) = [zeros(1, abs(bestLag)) current_signal(1, 1:end-abs(bestLag))];
    else
        % Shift left
        aligned_data(dir, :) = [current_signal(1, abs(bestLag)+1:end) zeros(1, abs(bestLag))];
    end
end

% % Figure for debugging purpose
% figure;
% imagesc(aligned_data)
% colormap(redblue)
% xlabel('frames')
% ylabel('repetitions')

%disp(lags);
end