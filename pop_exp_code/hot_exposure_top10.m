clear;
clc;
load('F:\Drought_pop_25.10\120407\exposure\Exposure_hotspot.mat','Exposure_hotspot');
[Country, R] = readgeoraster('F:\Drought_pop_25.10\Data\country\without_south\country.tif');
Country = double(Country); 
[rows, cols, time_steps] = size(Exposure_hotspot);

Exposure_mean = mean(Exposure_hotspot, 3, 'omitnan'); 
Exposure_mean(isnan(Exposure_mean)) = 0;

country_ids = unique(Country(:));
country_ids(isnan(country_ids)) = [];
num_countries = numel(country_ids);

CountryExposure = nan(num_countries, 1);
for k = 1:num_countries
    cid = country_ids(k);
    mask = (Country == cid);
    CountryExposure(k) = nansum(Exposure_mean(mask));
end

[sorted_exposure, sort_idx] = sort(CountryExposure, 'descend');
topN = 10;
top_ids = country_ids(sort_idx(1:topN));
top_values = sorted_exposure(1:topN);

result_table = table((1:topN)', top_ids, top_values * 1e-6, ...
    'VariableNames', {'Rank', 'CountryID', 'MeanExposure_million_per_year'});
disp(result_table);