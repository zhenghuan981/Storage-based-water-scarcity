clc; clear;
load('F:\Drought_pop_25.10\120323\scarcity\annual_severity.mat', 'annual_severity');
load('F:\Drought_pop_25.10\Data\hyde_pop\POP_2003_2024_05_279.mat', 'POP_2003_2024_05_279');
[rows, cols, nYears] = size(annual_severity);
years = (2003:2024)';

hotspot_threshold = -12;
hotspot_mask = annual_severity <= hotspot_threshold;  

%% annual hotspot exposure
Exposure_hotspot = nan(rows, cols, nYears);
for t = 1:nYears
    Exposure_hotspot(:,:,t) = hotspot_mask(:,:,t) .* POP_2003_2024_05_279(:,:,t);
end
save('F:\Drought_pop_25.10\120407\exposure\Exposure_hotspot.mat','Exposure_hotspot')

%% Scale of secondary administrative units
Exposure_hotspot_mean = nanmean(Exposure_hotspot, 3); 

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
    AdmExposure(k) = nansum(Exposure_hotspot_mean (mask));
end

POP_AdmExposure = nan(279, 720);
for k = 1:num_admin
    cid = admin_ids(k);
    mask = (Admin == cid);
    POP_AdmExposure(mask) = AdmExposure(k); 
    POP_AdmExposure(POP_AdmExposure==0) =nan;
end
[cankao,R]=geotiffread('F:\Hydro_drought_25.4\HD\Data\TWSA\TWSA_0p5_xu\cankao.tif');
out_tif  = 'F:\Drought_pop_25.10\120323\exposure\Exposure_hotspot_mean.tif';
geotiffwrite(out_tif, POP_AdmExposure, R);

hotspot_exposure = nan(nYears, 1);
for t = 1:nYears
    temp = Exposure_hotspot(:,:,t);
    hotspot_exposure (t) = sum(temp(:), 'omitnan');
end
hotspot_exposure = hotspot_exposure*1e-9;
aa =nanmean(hotspot_exposure);

years = (1:nYears)';   
y = hotspot_exposure(:);

valid = ~isnan(y);
x = years(valid);
y = y(valid);

mdl = fitlm(x, y);
slope     = mdl.Coefficients.Estimate(2);  
intercept = mdl.Coefficients.Estimate(1);
p_value   = mdl.Coefficients.pValue(2);     
se_slope  = mdl.Coefficients.SE(2);        
R2        = mdl.Rsquared.Ordinary;

fprintf('Slope = %.3f (billion/year)\n', slope);
fprintf('SE    = %.3f\n', se_slope);
fprintf('P     = %.4f\n', p_value);
fprintf('R²    = %.3f\n', R2);
