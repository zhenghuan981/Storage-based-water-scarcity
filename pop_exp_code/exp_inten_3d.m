%% Build a three-dimensional matrix of moderate/severe/extreme deficits
clear; clc;
load('F:\Drought_pop_25.10\Data\JPL_GRACE\Z_twsa_season.mat');
[rows, cols, time_steps] = size(Z_twsa_season);
nYear = time_steps / 12;
months_per_year = 12;

MeanSeverity = nan(rows, cols, nYear);
for y = 1:nYear
    idx1 = (y-1)*12 + 1;
    idx2 = y*12;
    X = Z_twsa_season(:,:,idx1:idx2);
    drought_mask = (X <= -1);

    X_masked = X;
    X_masked(~drought_mask) = NaN;

    tmp = mean(X_masked, 3, 'omitnan');

    no_drought = sum(drought_mask, 3) == 0;
    tmp(no_drought) = NaN;
    MeanSeverity(:,:,y) = tmp;
end

Moderate_deficit = false(rows, cols, nYear);   % -1.5 < X <= -1
Severe_deficit   = false(rows, cols, nYear);   % -2   < X <= -1.5
Extreme_deficit  = false(rows, cols, nYear);   % X <= -2
for y = 1:nYear
    X = MeanSeverity(:,:,y);
    Moderate_deficit(:,:,y) = (X > -1.5) & (X <= -1);
    Severe_deficit(:,:,y)   = (X > -2)   & (X <= -1.5);
    Extreme_deficit(:,:,y)  = (X <= -2);
end

landmask = any(~isnan(Z_twsa_season), 3);
for y = 1:nYear
    Moderate_deficit(:,:,y) = Moderate_deficit(:,:,y) & landmask;
    Severe_deficit(:,:,y)   = Severe_deficit(:,:,y)   & landmask;
    Extreme_deficit(:,:,y)  = Extreme_deficit(:,:,y)  & landmask;
end
save('F:\Drought_pop_25.10\120407\exposure_class\Moderate_deficit.mat','Moderate_deficit')
save('F:\Drought_pop_25.10\120407\exposure_class\Severe_deficit.mat','Severe_deficit')
save('F:\Drought_pop_25.10\120407\exposure_class\Extreme_deficit.mat','Extreme_deficit')
