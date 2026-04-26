clc; clear;
load('F:\Drought_pop_25.10\120407\exposure_class\Moderate_deficit.mat');
load('F:\Drought_pop_25.10\120407\exposure_class\Severe_deficit.mat');
load('F:\Drought_pop_25.10\120407\exposure_class\Extreme_deficit.mat');
aa = Extreme_deficit(:,:,22);
load('F:\Drought_pop_25.10\Data\hyde_pop\POP_2003_2024_05_279.mat', ...
    'POP_2003_2024_05_279');
[rows, cols, nYears] = size(Extreme_deficit);
years = (2003:2003+nYears-1)';


moderate_flag = double(Moderate_deficit == 1);
severe_flag   = double(Severe_deficit   == 1);
extreme_flag  = double(Extreme_deficit  == 1);
bb = extreme_flag(:,:,22);

Exposure_moderate = nan(rows, cols, nYears);
Exposure_severe   = nan(rows, cols, nYears);
Exposure_extreme  = nan(rows, cols, nYears);
for y = 1:nYears
    Exposure_moderate(:,:,y) = moderate_flag(:,:,y) .* POP_2003_2024_05_279(:,:,y);
    Exposure_severe(:,:,y)   = severe_flag(:,:,y)   .* POP_2003_2024_05_279(:,:,y);
    Exposure_extreme(:,:,y)  = extreme_flag(:,:,y)  .* POP_2003_2024_05_279(:,:,y);
end
save('F:\Drought_pop_25.10\120407\exposure_class\Exposure_moderate.mat','Exposure_moderate');
save('F:\Drought_pop_25.10\120407\exposure_class\Exposure_severe.mat','Exposure_severe');
save('F:\Drought_pop_25.10\120407\exposure_class\Exposure_extreme.mat','Exposure_extreme');


moderate_series = squeeze(sum(sum(Exposure_moderate, 1, 'omitnan'), 2, 'omitnan'));
severe_series   = squeeze(sum(sum(Exposure_severe,   1, 'omitnan'), 2, 'omitnan'));
extreme_series  = squeeze(sum(sum(Exposure_extreme,  1, 'omitnan'), 2, 'omitnan'));
mean_moderate = mean(moderate_series, 'omitnan');
mean_severe   = mean(severe_series,   'omitnan');
mean_extreme  = mean(extreme_series,  'omitnan');
sem_moderate = std(moderate_series, 0, 'omitnan') / sqrt(sum(~isnan(moderate_series)));
sem_severe   = std(severe_series,   0, 'omitnan') / sqrt(sum(~isnan(severe_series)));
sem_extreme  = std(extreme_series,  0, 'omitnan') / sqrt(sum(~isnan(extreme_series)));


series_names = {'Moderate','Severe','Extreme'};
all_series = [moderate_series, severe_series, extreme_series];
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

%% fig
mean_plot = [mean_moderate, mean_severe, mean_extreme] / 1e9;
sem_plot  = [sem_moderate, sem_severe, sem_extreme] / 1e9;
slope_plot    = slope / 1e6;
slope_se_plot = slope_se / 1e6;
names = {'Moderate','Severe','Extreme'};

figure('Color', 'w', 'Position', [250 180 850 620]); 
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

legend(names, 'Location', 'best', 'Box', 'off', 'FontSize', 22);

hold off;