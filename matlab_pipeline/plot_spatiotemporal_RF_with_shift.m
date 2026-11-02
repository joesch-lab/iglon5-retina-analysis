%% Shift average spatiotemporal RF so peak moves from -0.1s to +0.1s (in Δt)
% This shifts the DATA (time/lag dimension), not just the labels.
% Assumes:
%   avg_spatiotemp_noalign : nT x nX
%   avg_spatiotemp_align   : nT x nX
%   rf.filter_opt.latencies: seconds, length >= nT

[nT,nX] = size(avg_spatiotemp_noalign);

% lag axis Δt (ms)
dt_ms = rf.filter_opt.latencies(:) * 1000;
dt_ms = dt_ms(1:nT);
bin_ms = median(diff(dt_ms));  % e.g. 25 ms

% desired shift: -100 ms -> +100 ms  ==> +200 ms
shift_ms = 300;
k = round(shift_ms / bin_ms);  % bins to shift (positive means move features to later lags)

avg_noalign_shifted = shift2d_time(avg_spatiotemp_noalign, k);
avg_align_shifted   = shift2d_time(avg_spatiotemp_align,   k);

%% Plot (choose one: Δt or τ)
use_tau = false;  % set true to plot tau = -Δt

if use_tau
    y_ms = -dt_ms;
    ylab = 'Time before response \tau (ms)';
else
    y_ms = dt_ms;
    ylab = 'Lag \Deltat (ms): response at t+\Deltat for stimulus at t';
end

% crop view (edit as needed)
ymin = -100; ymax = 1600;
keep = (y_ms >= ymin) & (y_ms <= ymax);

y_plot = y_ms(keep);
A = avg_noalign_shifted(keep,:);
B = avg_align_shifted(keep,:);

% ensure y increases upward
[y_plot,ord] = sort(y_plot,'ascend');
A = A(ord,:); B = B(ord,:);

figure;
subplot(1,2,1);
imagesc(1:nX, y_plot, A); set(gca,'YDir','normal');
colormap(flipud(othercolor("RdBu11"))); caxis([-0.12 0.12]);
xlabel('Position, x'); ylabel(ylab);
title('No temporal alignment (shifted -0.1s to +0.1s)');

subplot(1,2,2);
imagesc(1:nX, y_plot, B); set(gca,'YDir','normal');
colormap(flipud(othercolor("RdBu11"))); caxis([-0.15 0.15]);
xlabel('Position, x'); ylabel(ylab);
title('Temporally aligned (shifted -0.1s to +0.1s)');


%%
function M2 = shift2d_time(M, k)
% Shift matrix M along rows by k bins.
% k > 0: shift down (to later lags), pad top with NaN
% k < 0: shift up   (to earlier lags), pad bottom with NaN
    [nT,nX] = size(M);
    M2 = nan(nT,nX);

    if k == 0
        M2 = M;
    elseif k > 0
        if k < nT
            M2(1+k:end,:) = M(1:end-k,:);
        end
    else % k < 0
        k2 = -k;
        if k2 < nT
            M2(1:end-k2,:) = M(1+k2:end,:);
        end
    end
end