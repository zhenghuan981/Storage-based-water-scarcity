%% annual_severity (used to identify annual hotspots) (yearly cumulative water storage deficit)
clc; clear;
load('F:\Drought_pop_25.10\Data\JPL_GRACE\Z_twsa_season.mat');
[rows, cols, time_steps] = size(Z_twsa_season);
nYears = floor(time_steps / 12);
annual_severity  = nan(rows, cols, nYears);  
for i = 1:rows
    for j = 1:cols

        ts_twsa = squeeze(Z_twsa_season(i, j, :));
        if all(isnan(ts_twsa))
            continue;
        end
        for y = 1:nYears
            idx_start = (y - 1) * 12 + 1;
            idx_end   = y * 12;
            year_idx  = idx_start:idx_end;
            year_vals = ts_twsa(year_idx);

            deficit_vals = year_vals(year_vals <= -1 & ~isnan(year_vals));
            if isempty(deficit_vals)
                annual_severity(i, j, y) = 0;
            else
                annual_severity(i, j, y) = sum(deficit_vals);
            end

        end
    end
    disp(i)
end
save('F:\Drought_pop_25.10\120323\scarcity\annual_severity.mat', ...
     'annual_severity');

