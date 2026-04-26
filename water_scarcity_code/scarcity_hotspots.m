%% annual scarcity
clc; clear;
load('F:\Drought_pop_25.10\120323\scarcity\annual_severity.mat','annual_severity')
[rows, cols, nYears] = size(annual_severity);
years = (2003:2024)';

hotspot_threshold = -12;
hotspot_mask = annual_severity <= hotspot_threshold;

%% Consider area weighting
landmask = any(~isnan(annual_severity), 3);
[cankao,R] = geotiffread('F:\Hydro_drought_25.4\HD\Data\TWSA\TWSA_0p5_xu\cankao.tif');
lat = (R.LatitudeLimits(2) - R.CellExtentInLatitude/2 : ...
      -R.CellExtentInLatitude : ...
       R.LatitudeLimits(1) + R.CellExtentInLatitude/2)';
lat = lat(1:rows);
R_earth = 6371;   % km
dlat = deg2rad(0.5);
dlon = deg2rad(0.5);
area_row = (R_earth^2) * dlat * dlon .* cos(deg2rad(lat));  
cellArea = repmat(area_row, 1, cols);                        
cellArea(~landmask) = NaN;

%% 3) 统计每年热点面积占比（面积加权）
hotspot_area = nan(nYears,1);       
land_area = nan(nYears,1);          
hotspot_ratio = nan(nYears,1);     
for y = 1:nYears
    tmp_hot = hotspot_mask(:,:,y);
    tmp_dro = drought_mask(:,:,y);
    tmp_sev = annual_severity(:,:,y);

    valid_land = ~isnan(tmp_sev) & ~isnan(cellArea);
    hotspot_area(y) = nansum(cellArea(tmp_hot & valid_land), 'all');
    land_area(y) = nansum(cellArea(valid_land), 'all');
    hotspot_ratio(y) = hotspot_area(y) / land_area(y) * 100;
end

%% linear regression
% mdl = fitlm(years, hotspot_ratio);
mdl = fitlm(years,  hotspot_area);
slope = mdl.Coefficients.Estimate(2);
p_value = mdl.Coefficients.pValue(2);
R2 = mdl.Rsquared.Ordinary;
fprintf('Hotspot area trend: slope = %.4f %%/yr, p = %.4f, R2 = %.3f\n', ...
    slope, p_value, R2);

figure;
% plot(years, hotspot_ratio, 'o-', 'LineWidth', 1.5); hold on;
plot(years, hotspot_area, 'o-', 'LineWidth', 1.5); hold on;
plot(years, predict(mdl, years), '--', 'LineWidth', 1.5);
xlabel('Year');
ylabel('Hotspot area ratio (%)');
title(sprintf('Annual hotspot area ratio (severity <= %d), slope = %.3f %%/yr, p = %.3f', ...
    hotspot_threshold, slope, p_value));
legend('Observed','Trend','Location','best');


%% Hotspot spatial map (fig2.a)
hotspot_frequency = sum(hotspot_mask, 3, 'omitnan'); %% hotspot years
[cankao,R]=geotiffread('F:\Hydro_drought_25.4\HD\Data\TWSA\TWSA_0p5_xu\cankao.tif'); 
[lat, lon] = geographicGrid(R); 
greenland_shape = shaperead('F:\Hydro_drought_25.4\greenland\greenland.shp'); 
greenland_mask = inpolygon(lon, lat, [greenland_shape.X], [greenland_shape.Y]); 
antarctica_mask = lat < -60;
remove_mask = greenland_mask | antarctica_mask; 
hotspot_frequency(remove_mask)= NaN;
geotiffwrite('F:\Drought_pop_25.10\120323\scarcity\hotspot_frequency.tif', hotspot_frequency, R);
save('F:\Drought_pop_25.10\120323\scarcity\hotspot_frequency.mat','hotspot_frequency')

%%  NaN-aware convolution
if exist('R','var') && isprop(R,'CellExtentInLatitude')
    res_deg_lat = abs(R.CellExtentInLatitude);
    res_deg_lon = abs(R.CellExtentInLongitude);
else
    res_deg_lat = 0.5;
    res_deg_lon = 0.5;
end

sigma_km   = 100;           % Target Gaussian radius(100km)
km_per_deg = 111;           % 1° ≈ 111 km
sigma_deg  = sigma_km / km_per_deg;    % ~1.35°
sigma_pix  = sigma_deg / mean([res_deg_lat res_deg_lon]);

rad = ceil(3*sigma_pix);             
[xg, yg] = meshgrid(-rad:rad, -rad:rad);
H = exp(-(xg.^2 + yg.^2) / (2*sigma_pix^2));
H = H / sum(H(:));                     

M = ~isnan(hotspot_frequency);
S0 =hotspot_frequency;
S0(~M) = 0;

num = imfilter(S0, H, 'circular', 'same');        
den = imfilter(double(M), H, 'circular', 'same');   
hotspot_frequency_smooth = num ./ den;

thr = 0.5* max(den(:));     
hotspot_frequency_smooth(den < thr) = NaN;
[cankao,R]=geotiffread('F:\Hydro_drought_25.4\HD\Data\TWSA\TWSA_0p5_xu\cankao.tif');
geotiffwrite('F:\Drought_pop_25.10\120323\scarcity\hotspot_frequency_smooth.tif', hotspot_frequency_smooth, R);


