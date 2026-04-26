clc; clear;
load('F:\Drought_pop_25.10\120407\exposure_class\Short_deficit.mat','Short_deficit')
load('F:\Drought_pop_25.10\120407\exposure_class\Mid_deficit.mat','Mid_deficit')
load('F:\Drought_pop_25.10\120407\exposure_class\Long_deficit.mat','Long_deficit')
load('F:\Drought_pop_25.10\Data\hyde_pop\POP_2003_2024_05_279.mat', ...
    'POP_2003_2024_05_279');
[rows, cols, nYears] = size(Short_deficit);
years = (2003:2003+nYears-1)';

short_flag  = double(Short_deficit ==1);
medium_flag = double(Mid_deficit ==1);
long_flag   = double(Long_deficit   == 1);

Exposure_short  = nan(rows, cols, nYears);
Exposure_medium = nan(rows, cols, nYears);
Exposure_long   = nan(rows, cols, nYears);
for y = 1:nYears
    Exposure_short(:,:,y)  = short_flag(:,:,y)  .* POP_2003_2024_05_279(:,:,y);
    Exposure_medium(:,:,y) = medium_flag(:,:,y) .* POP_2003_2024_05_279(:,:,y);
    Exposure_long(:,:,y)   = long_flag(:,:,y)   .* POP_2003_2024_05_279(:,:,y);
end

% save('F:\Drought_pop_25.10\120407\exposure_class\Exposure_short.mat','Exposure_short');
% save('F:\Drought_pop_25.10\120407\exposure_class\Exposure_medium.mat','Exposure_medium');
% save('F:\Drought_pop_25.10\120407\exposure_class\Exposure_long.mat','Exposure_long');


short_series  = squeeze(sum(sum(Exposure_short,  1, 'omitnan'), 2, 'omitnan'));
medium_series = squeeze(sum(sum(Exposure_medium, 1, 'omitnan'), 2, 'omitnan'));
long_series   = squeeze(sum(sum(Exposure_long,   1, 'omitnan'), 2, 'omitnan'));
mean_short  = mean(short_series,  'omitnan');
mean_medium = mean(medium_series, 'omitnan');
mean_long   = mean(long_series,   'omitnan');
sem_short  = std(short_series,  0, 'omitnan') / sqrt(sum(~isnan(short_series)));
sem_medium = std(medium_series, 0, 'omitnan') / sqrt(sum(~isnan(medium_series)));
sem_long   = std(long_series,   0, 'omitnan') / sqrt(sum(~isnan(long_series)));

%% trend analysis
series_names = {'Short','Medium','Long'};
all_series = [short_series, medium_series, long_series];

slope    = nan(1,3);
slope_se = nan(1,3);
p_value  = nan(1,3);
R2       = nan(1,3);

for k = 1:3
    y = all_series(:,k);
    idx = ~isnan(y);
    x = years(idx);
    y = y(idx);

    if numel(x) >= 4
        X = [ones(numel(x),1), x];
        b = X \ y;

        slope(k) = b(2);

        y_pred = X * b;
        res = y - y_pred;
        s2  = sum(res.^2) / (numel(x)-2);

        covb = s2 * inv(X' * X);
        slope_se(k) = sqrt(covb(2,2));

        t_val = slope(k) / slope_se(k);
        p_value(k) = 2 * (1 - tcdf(abs(t_val), numel(x)-2));

        SS_res = sum(res.^2);
        SS_tot = sum((y - mean(y)).^2);
        R2(k) = 1 - SS_res / SS_tot;
    end
end

T_series = table(years, short_series, medium_series, long_series, ...
    'VariableNames', {'Year','Short','Medium','Long'});
disp(T_series)
T_stats = table(series_names', ...
    [mean_short; mean_medium; mean_long], ...
    [sem_short; sem_medium; sem_long], ...
    slope', slope_se', p_value', R2', ...
    'VariableNames', {'Type','Mean','SEM','Slope_per_year','Slope_SE','P_value','R2'});
disp(T_stats)


%% fig
mean_plot = [mean_short, mean_medium, mean_long] / 1e9;
sem_plot  = [sem_short, sem_medium, sem_long] / 1e9;
slope_plot    = slope / 1e6;
slope_se_plot = slope_se / 1e6;
names = {'Short','Medium','Long'};
figure('Color', 'w', 'Position', [250 180 800 600]); 
hold on;

colors = [
    242 181 62;
    239 128 53;
    206 52 70;
] / 255;

for i = 1:3
    errorbar(mean_plot(i), slope_plot(i), ...
        slope_se_plot(i), slope_se_plot(i), ...
        sem_plot(i), sem_plot(i), 'o', ...
        'MarkerSize', 8, ...
        'MarkerFaceColor', colors(i,:), ...
        'MarkerEdgeColor', colors(i,:), ...
        'Color', colors(i,:), ...
        'CapSize', 8, ...
        'LineWidth', 2.3);
end

ax = gca;
ax.Box = 'off';
ax.LineWidth = 1.5;
ax.FontSize = 18;
ax.FontName = 'Arial';
ax.TickDir = 'in';

xlabel('Mean exposed population (billion persons)', 'FontSize', 18);
ylabel('Trend (million persons yr^{-1})', 'FontSize', 18);

legend(names, 'Location', 'best', 'Box', 'off', 'FontSize', 14);

hold off;