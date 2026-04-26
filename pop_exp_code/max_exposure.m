clear;
clc;
load('F:\Drought_pop_25.10\Data\hyde_pop\POP_2003_2024_05_279');
load('F:\Drought_pop_25.10\Data\JPL_GRACE\Z_twsa_season.mat') ;
[rows, cols, time_steps] = size(Z_twsa_season);
threshold = -1;

start_year = 2003;
end_year   = 2024;
num_years  = end_year - start_year + 1;

scarcity_flag = (Z_twsa_season <= threshold);
scarcity_flag(isnan(Z_twsa_season)) = 0;

months_per_year = 12;
scarcity_year_flag = zeros(rows, cols, num_years);
for y = 1:num_years
    month_start = (y-1)*months_per_year + 1;
    month_end   = y*months_per_year;
    scarcity_year_flag(:, :, y) = max(scarcity_flag(:, :, month_start:month_end), [], 3); 
end
aa = scarcity_year_flag(:,:,20);

%% annual max exposure
for y = 1:num_years
    Exposure_pop(:,:,y) = scarcity_year_flag(:,:,y) .* POP_2003_2024_05_279(:,:,y);
end
save('F:\Drought_pop_25.10\120323\exposure\Exposure_pop.mat','Exposure_pop');

%% Scale of secondary administrative units
Exposure_mean = nanmean(Exposure_pop, 3);  
[Admin, ~] = readgeoraster('F:\Drought_pop_25.10\Data\adm1234\adm_mask.tif');
Admin = double(Admin);
Admin(Admin==1102)=nan; Admin(Admin==1100)=nan; Admin(Admin==1101)=nan;
Admin(Admin==1103)=nan; Admin(Admin==1104)=nan; Admin(Admin==1105)=nan;
Admin(Admin==65535)=nan;

admin_ids = unique(Admin(:));
admin_ids(isnan(admin_ids)) = [];
num_admin = numel(admin_ids);

AdmExposure = nan(num_admin, 1);
for k = 1:num_admin
    cid = admin_ids(k);
    mask = (Admin == cid);
    AdmExposure(k) = nansum(Exposure_mean(mask));
end

POP_AdmExposure = nan(279, 720);
for k = 1:num_admin
    cid = admin_ids(k);
    mask = (Admin == cid);
    POP_AdmExposure(mask) = AdmExposure(k); 
    POP_AdmExposure(POP_AdmExposure==0) =nan;
end
[cankao,R]=geotiffread('F:\Hydro_drought_25.4\HD\Data\TWSA\TWSA_0p5_xu\cankao.tif');
out_tif  = 'F:\Drought_pop_25.10\120323\exposure\Exposure_pop_mean.tif';
geotiffwrite(out_tif, POP_AdmExposure, R);

Annual_exp = zeros(22,1);
for y = 1:22
    X = Exposure_pop(:,:,y);
    Annual_exp(y) = nansum(X(:));  
end
Annual_exp = Annual_exp*1e-9; 




