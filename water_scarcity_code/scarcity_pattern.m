%% Annual average months of water scarcity
clear; clc;
load('F:\Drought_pop_25.10\Data\JPL_GRACE\Z_twsa_season.mat');  %% WSDI
[rows, cols, time_steps] = size(Z_twsa_season);
nYear = time_steps / 12;  
months_per_year = 12;

ExtremeCount = zeros(rows, cols, nYear);
for y = 1:nYear
    month_start = (y-1)*months_per_year + 1;
    month_end   = y*months_per_year;
   
    X = Z_twsa_season(:,:,month_start:month_end);
    flag = (X <= -1) ; %% WSDI<= -1
    ExtremeCount(:,:,y) = sum(flag, 3);   
end
totalFreq_mean = mean(ExtremeCount, 3, 'omitnan');  


%% NaN-aware convolution
if exist('R','var') && isprop(R,'CellExtentInLatitude')
    res_deg_lat = abs(R.CellExtentInLatitude);
    res_deg_lon = abs(R.CellExtentInLongitude);
else
    res_deg_lat = 0.5;
    res_deg_lon = 0.5;
end
sigma_km   = 100;           % Target Gaussian radius (150km)
km_per_deg = 111;           % 1° ≈ 111 km
sigma_deg  = sigma_km / km_per_deg;    % ~1.35°
sigma_pix  = sigma_deg / mean([res_deg_lat res_deg_lon]);

rad = ceil(3*sigma_pix);             
[xg, yg] = meshgrid(-rad:rad, -rad:rad);
H = exp(-(xg.^2 + yg.^2) / (2*sigma_pix^2));
H = H / sum(H(:));                     

M = ~isnan(totalFreq_mean);
S0 = totalFreq_mean;
S0(~M) = 0;

num = imfilter(S0, H, 'circular', 'same');         
den = imfilter(double(M), H, 'circular', 'same');   
totalFreq_mean_smooth = num ./ den;

thr = 0.5* max(den(:));  
totalFreq_mean_smooth(den < thr) = NaN;

imagesc(totalFreq_mean_smooth);
colorbar;
title('Slope smoothed with 150 km Gaussian filter');

[cankao,R]=geotiffread('F:\Hydro_drought_25.4\HD\Data\TWSA\TWSA_0p5_xu\cankao.tif');
geotiffwrite('F:\Drought_pop_25.10\120407\scarcity\months_pattern_smooth.tif',totalFreq_mean_smooth,R)


