%% Trend of annual affected area
clear; clc;
load('F:\Drought_pop_25.10\Data\hyde_pop\POP_2003_2024_05_279');
load('F:\Drought_pop_25.10\Data\JPL_GRACE\Z_twsa_season.mat') ;
[rows, cols, time_steps] = size(Z_twsa_season);
threshold = -1;
start_year = 2003;
end_year   = 2024;
num_years  = end_year - start_year + 1;

scarcity_flag = (Z_twsa_season <= threshold); 
scarcity_flag (isnan(Z_twsa_season)) = 0;

months_per_year = 12;
scarcity_year_flag = zeros(rows, cols, num_years);
for y = 1:num_years
    month_start = (y-1)*months_per_year + 1;
    month_end   = y*months_per_year;
    scarcity_year_flag(:, :, y) = max(scarcity_flag(:, :, month_start:month_end), [], 3); 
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
area_row = (R_earth^2) * dlat * dlon .* cos(deg2rad(lat));   % km²
cellArea_km2 = repmat(area_row, 1, cols);
cellArea_ha = cellArea_km2 * 100; % ha

landmask = any(~isnan(Z_twsa_season), 3);
cellArea_ha(~landmask) = NaN;

%% annual affected area
Area_year = nan(num_years,1);
for y = 1:num_years
    occur = scarcity_year_flag(:,:,y);   % 0/1
    mask = (occur == 1);
    Area_year(y) = nansum(cellArea_ha(mask), 'all');
end
Area_year = Area_year*1e-9;
Area_mean = mean(Area_year, 'omitnan');   % ha
Area_se   = std(Area_year, 0, 'omitnan') / sqrt(sum(~isnan(Area_year)));

%% linear regression
years = (2003:2003+num_years-1)';
mdl = fitlm(years, Area_year);
slope     = mdl.Coefficients.Estimate(2);   
slope_se  = mdl.Coefficients.SE(2);        
p_value   = mdl.Coefficients.pValue(2);
intercept = mdl.Coefficients.Estimate(1);
R2        = mdl.Rsquared.Ordinary;

