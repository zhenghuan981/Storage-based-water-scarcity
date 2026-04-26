%% Trend of annual duration
clear; clc;
load('F:\Drought_pop_25.10\Data\JPL_GRACE\Z_twsa_season.mat');
[rows, cols, time_steps] = size(Z_twsa_season);
nYear = time_steps / 12;   
months_per_year = 12;

ExtremeCount = zeros(rows, cols, nYear);
for y = 1:nYear
    month_start = (y-1)*months_per_year + 1;
    month_end   = y*months_per_year;
    X = Z_twsa_season(:,:,month_start:month_end);
    flag = (X <= -1) ; %% WSDI<= -1
    ExtremeCount(:,:,y) = sum(flag, 3);    % Accumulated months per year
end

AnnualMean_nonzero = nan(nYear,1);
for y = 1:nYear
    X = ExtremeCount(:,:,y);
    mask = (X > 0) & ~isnan(X);
    if any(mask(:))
        AnnualMean_nonzero(y) = mean(X(mask), 'omitnan');
    end
end
AnnualMean_nonzero_mean = mean(AnnualMean_nonzero, 'omitnan');
AnnualMean_nonzero_se   = std(AnnualMean_nonzero, 0, 'omitnan') / sqrt(sum(~isnan(AnnualMean_nonzero)));

%% piecewise linear regression
y = AnnualMean_nonzero(:);
t = years(:);

valid = ~isnan(t) & ~isnan(y);
t = t(valid);
y = y(valid);
n = length(t);

min_seg = 3;
cand_idx = (min_seg+1):(n-min_seg);
cand_tc  = t(cand_idx);

RSS_all = nan(length(cand_tc),1);
mdl_all = cell(length(cand_tc),1);

for ii = 1:length(cand_tc)
    tc = cand_tc(ii);

    x1 = t;
    x2 = max(0, t - tc);

    mdl = fitlm([x1, x2], y);

    mdl_all{ii} = mdl;
    RSS_all(ii) = mdl.SSE; 
end

[RSS_best, best_idx] = min(RSS_all);
best_tc  = cand_tc(best_idx);
best_mdl = mdl_all{best_idx};

coef = best_mdl.Coefficients.Estimate;
pval = best_mdl.Coefficients.pValue;

intercept_pw = coef(1);
beta1 = coef(2);   
beta2 = coef(3);  

slope_before = beta1;
p_before     = pval(2);
se_before = best_mdl.Coefficients.SE(2);

slope_after = beta1 + beta2;

% ===== H0: beta1 + beta2 = 0 =====
CovB = best_mdl.CoefficientCovariance;
var_after = CovB(2,2) + CovB(3,3) + 2*CovB(2,3);
se_after  = sqrt(var_after);
t_after   = slope_after / se_after;
df        = best_mdl.DFE;
p_after   = 2 * (1 - tcdf(abs(t_after), df));

R2_pw    = best_mdl.Rsquared.Ordinary;
R2adj_pw = best_mdl.Rsquared.Adjusted;

x1_best = t;
x2_best = max(0, t - best_tc);
y_fit_pw = predict(best_mdl, [x1_best, x2_best]);

