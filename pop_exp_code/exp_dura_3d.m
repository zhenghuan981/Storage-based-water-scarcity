%% Build a three-dimensional matrix of short/medium/long-term deficits
clear; clc;
load('F:\Drought_pop_25.10\Data\JPL_GRACE\Z_twsa_season.mat');   % Z_twsa_season
[rows, cols, time_steps] = size(Z_twsa_season);
nYear = time_steps / 12;      % 22
months_per_year = 12;

ExtremeCount = zeros(rows, cols, nYear);
for y = 1:nYear
    month_start = (y-1)*months_per_year + 1;
    month_end   = y*months_per_year;
    X = Z_twsa_season(:,:,month_start:month_end);
    flag = (X <= -1);
    ExtremeCount(:,:,y) = sum(flag, 3, 'omitnan');
end

Short_deficit = false(rows, cols, nYear);   % 1–3
Mid_deficit   = false(rows, cols, nYear);   % 4-6
Long_deficit  = false(rows, cols, nYear);   % >6
for y = 1:nYear
    X = ExtremeCount(:,:,y);
    Short_deficit(:,:,y) = (X >= 1) & (X <= 3);
    Mid_deficit(:,:,y)   = (X >= 4) & (X <= 6);
    Long_deficit(:,:,y)  = (X > 6);
end

landmask = any(~isnan(Z_twsa_season), 3);
for y = 1:nYear
    Short_deficit(:,:,y) = Short_deficit(:,:,y) & landmask;
    Mid_deficit(:,:,y)   = Mid_deficit(:,:,y)   & landmask;
    Long_deficit(:,:,y)  = Long_deficit(:,:,y)  & landmask;
end
aa = Short_deficit(:,:,1);
bb = Long_deficit(:,:,22);
save('F:\Drought_pop_25.10\120407\exposure_class\Short_deficit.mat','Short_deficit')
save('F:\Drought_pop_25.10\120407\exposure_class\Mid_deficit.mat','Mid_deficit')
save('F:\Drought_pop_25.10\120407\exposure_class\Long_deficit.mat','Long_deficit')
