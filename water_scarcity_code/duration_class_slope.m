%% Area affected by short/medium/long-term deficit
clear; clc;
load('F:\Drought_pop_25.10\Data\JPL_GRACE\Z_twsa_season.mat');
[rows, cols, time_steps] = size(Z_twsa_season);
nYear = time_steps / 12;   % = 22
months_per_year = 12;

ExtremeCount = zeros(rows, cols, nYear);
for y = 1:nYear
    month_start = (y-1)*months_per_year + 1;
    month_end   = y*months_per_year;
    X = Z_twsa_season(:,:,month_start:month_end);
    flag = (X <= -1) ;
    ExtremeCount(:,:,y) = sum(flag, 3);  
end

%% Consider area weighting
[cankao,R] = geotiffread('F:\Hydro_drought_25.4\HD\Data\TWSA\TWSA_0p5_xu\cankao.tif');
lat = (R.LatitudeLimits(2) - R.CellExtentInLatitude/2 : ...
      -R.CellExtentInLatitude : ...
       R.LatitudeLimits(1) + R.CellExtentInLatitude/2)';
lat = lat(1:rows);
R_earth = 6371; % km
dlat = deg2rad(0.5);
dlon = deg2rad(0.5);
area_row = (R_earth^2) * dlat * dlon .* cos(deg2rad(lat));   % km^2
cellArea_km2 = repmat(area_row, 1, cols);
cellArea_ha  = cellArea_km2 * 100;                           % ha

landmask = any(~isnan(Z_twsa_season), 3);
cellArea_ha(~landmask) = NaN;

%% Areas of different deficit duration
Area_short = nan(nYear,1);   % 1–3months
Area_mid   = nan(nYear,1);   % 4–6months
Area_long  = nan(nYear,1);   % >6months
for y = 1:nYear
    X = ExtremeCount(:,:,y);

    mask_short = (X >= 1) & (X <= 3);
    mask_mid   = (X >= 4) & (X <= 6);
    mask_long  = (X > 6);
    Area_short(y) = nansum(cellArea_ha(mask_short), 'all');
    Area_mid(y)   = nansum(cellArea_ha(mask_mid),   'all');
    Area_long(y)  = nansum(cellArea_ha(mask_long),  'all');
end
Area_short = Area_short*1e-9;
Area_mid = Area_mid*1e-9;
Area_long = Area_long*1e-9;

%% linear regression
years = (2003:2003+nYear-1)';

mdl_short       = fitlm(years, Area_short);
slope_short     = mdl_short.Coefficients.Estimate(2);
se_short        = mdl_short.Coefficients.SE(2);
p_short         = mdl_short.Coefficients.pValue(2);
R2_short        = mdl_short.Rsquared.Ordinary;

mdl_mid         = fitlm(years, Area_mid);
slope_mid       = mdl_mid.Coefficients.Estimate(2);
se_mid          = mdl_mid.Coefficients.SE(2);
p_mid           = mdl_mid.Coefficients.pValue(2);
R2_mid          = mdl_mid.Rsquared.Ordinary;

mdl_long        = fitlm(years, Area_long);
slope_long      = mdl_long.Coefficients.Estimate(2);
se_long         = mdl_long.Coefficients.SE(2);
p_long          = mdl_long.Coefficients.pValue(2);
R2_long         = mdl_long.Rsquared.Ordinary;

mean_short = mean(Area_short, 'omitnan');
mean_mid   = mean(Area_mid,   'omitnan');
mean_long  = mean(Area_long,  'omitnan');

semean_short = std(Area_short, 0, 'omitnan') / sqrt(sum(~isnan(Area_short)));
semean_mid   = std(Area_mid,   0, 'omitnan') / sqrt(sum(~isnan(Area_mid)));
semean_long  = std(Area_long,  0, 'omitnan') / sqrt(sum(~isnan(Area_long)));

