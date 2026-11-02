function [radial_profiles, r_centers] = compute_radial_profile_rf (spatial_stack, radius, dr)
        
% funct to compute radial profile of radius (pixel) and dr (radial bin
% width)
% spatial_stack: x:y:n_neurons (e.g. 101x101xnneurons)

    radial_profiles = zeros(size(spatial_stack,3),radius/dr);
    
    for ii = 1 : size(spatial_stack,3)
        
        spatial_i = squeeze(spatial_stack(:,:,ii));
        [Nx,Ny] = size(spatial_i);
        
        % centre
        cx = (Nx + 1) / 2;            
        cy = (Ny + 1) / 2;
        
        % radius map
        [x, y] = meshgrid(1:Ny, 1:Nx);
        r_pix  = sqrt((x - cx).^2 + (y - cy).^2);
        
        % radial bins form 0 to radius
        edges   = 0:dr:radius;                      
        bin_idx = discretize(r_pix, edges);  
        
        % restrict to radius
        mask    = r_pix <= radius;
        vals    = spatial_i(mask);
        bins    = bin_idx(mask);
        
        % radial average: mean RF value in each annulus
        radial_profile = accumarray(bins(:), vals(:), [], @mean);
        radial_profiles(ii,:) = radial_profile';
        
        %  radius for each bin (bin centers)
        r_centers = edges(1:end-1) + dr/2;
        
%         % plot
%         figure;
%         plot(r_centers, radial_profile, 'k-', 'LineWidth', 2);
%         xlabel('Radius (pixels)');
%         ylabel('RF amplitude');
%         title('Radial profile of spatial RF');
%         box off;
    end
end