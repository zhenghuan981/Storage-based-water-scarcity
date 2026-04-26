%% Area affected by moderate/severity/extreme intensity deficit
clear; clc;
load('F:\Drought_pop_25.10\Data\JPL_GRACE\Z_twsa_season.mat');
[rows, cols, time_steps] = size(Z_twsa_season);
nYear = time_steps / 12;
months_per_year = 12;

%% Annual average deficit intensity
MeanSeverity = nan(rows, cols, nYear);
for y = 1:nYear
    idx1 = (y-1)*12 + 1;
    idx2 = y*12;
    X = Z_twsa_season(:,:,idx1:idx2);
    deficit_mask = (X <= -1);

    X_masked = X;
    X_masked(~deficit_mask) = NaN;
    tmp = mean(X_masked, 3, 'omitnan');

    no_deficit = sum(deficit_mask,3) == 0;
    tmp(no_deficit) = NaN;

    MeanSeverity(:,:,y) = tmp;
end

%% Consider area weighting
[cankao,R] = geotiffread('F:\Hydro_drought_25.4\HD\Data\TWSA\TWSA_0p5_xu\cankao.tif');
lat = (R.LatitudeLimits(2) - R.CellExtentInLatitude/2 : ...
    -R.CellExtentInLatitude : ...
    R.LatitudeLimits(1) + R.CellExtentInLatitude/2)';
lat = lat(1:rows);
R_earth = 6371;
dlat = deg2rad(0.5);
dlon = deg2rad(0.5);
area_row = (R_earth^2) * dlat * dlon .* cos(deg2rad(lat));
cellArea = repmat(area_row, 1, cols) * 100; % ha

landmask = any(~isnan(Z_twsa_season),3);
cellArea(~landmask) = NaN;

%% Areas of different deficit intensities
Area_mod  = nan(nYear,1);
Area_sev  = nan(nYear,1);
Area_ext  = nan(nYear,1);
for y = 1:nYear
    X = MeanSeverity(:,:,y);

    mask_mod = (X > -1.5) & (X <= -1);
    mask_sev = (X > -2)   & (X <= -1.5);
    mask_ext = (X <= -2);

    Area_mod(y) = nansum(cellArea(mask_mod),'all');
    Area_sev(y) = nansum(cellArea(mask_sev),'all');
    Area_ext(y) = nansum(cellArea(mask_ext),'all');
end
Area_mod = Area_mod*1e-9;
Area_sev = Area_sev*1e-9;
Area_ext = Area_ext*1e-9;

%% linear regression
years = (2003:2003+nYear-1)';

mdl_mod = fitlm(years, Area_mod);
slope_mod = mdl_mod.Coefficients.Estimate(2);
se_mod    = mdl_mod.Coefficients.SE(2);
p_mod     = mdl_mod.Coefficients.pValue(2);
R2_mod    = mdl_mod.Rsquared.Ordinary;

mdl_sev = fitlm(years, Area_sev);
slope_sev = mdl_sev.Coefficients.Estimate(2);
se_sev    = mdl_sev.Coefficients.SE(2);
p_sev     = mdl_sev.Coefficients.pValue(2);
R2_sev    = mdl_sev.Rsquared.Ordinary;

mdl_ext = fitlm(years, Area_ext);
slope_ext = mdl_ext.Coefficients.Estimate(2);
se_ext    = mdl_ext.Coefficients.SE(2);
p_ext     = mdl_ext.Coefficients.pValue(2);
R2_ext    = mdl_ext.Rsquared.Ordinary;

mean_mod = mean(Area_mod,'omitnan');
mean_sev = mean(Area_sev,'omitnan');
mean_ext = mean(Area_ext,'omitnan');

semean_mod = std(Area_mod,'omitnan')/sqrt(nYear);
semean_sev = std(Area_sev,'omitnan')/sqrt(nYear);
semean_ext = std(Area_ext,'omitnan')/sqrt(nYear);

