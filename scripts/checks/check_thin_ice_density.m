clear
clc

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
load(fullfile(repoRoot,'data','final', ...
    'snow_model_matchups_with_models.mat'),'D')

%% SETTINGS

hi_lim = 0.60;

% Identify temperature column
vars = string(D.Properties.VariableNames);
tempVars = vars(contains(lower(vars),"temp"));

disp('Available temperature variables:')
disp(tempVars')

if numel(tempVars) == 1
    temp_col = tempVars(1);
else
    temp_col = string(input( ...
        'Enter bulk ice temperature column: ','s'));
end

%% OBSERVATIONS

date = datetime(D.date);
mo = month(date);

hi = D.ice_thickness_m;
Ti = D.(temp_col);
rho = D.density_lab_kgm3;
hs = D.hs;

dataset = string(D.dataset);

isFYI = strcmpi(string(D.ice_age),'FYI');
isSvalbard = contains(lower(dataset),"svalbard");

valid = isFYI & ~isSvalbard & ...
    isfinite(hi) & isfinite(Ti) & isfinite(rho);

%% EXISTING TEMPERATURE PARAMETERIZATION
% No fitting

wT = min(max(Ti./(-2.5),0),1);

rho_warm = 843 + 26.*min(hi,2.1);

rho_cold = 906 + 5.*min(hi./1.1,1) ...
    - max(hi-1.1,0);

rho_pred = wT.*rho_cold + (1-wT).*rho_warm;

residual = rho_pred-rho;

%% GROUPS

groups = {
    valid & ismember(mo,[10 11]) & hi < hi_lim
    valid & ismember(mo,[12 1 2]) & hi < hi_lim
    valid & ismember(mo,[3 4 5]) & hi < hi_lim
    valid & ismember(mo,[12 1 2]) & hi >= hi_lim
    valid & ismember(mo,[3 4 5]) & hi >= hi_lim
    };

names = [
    "Thin freeze-up FYI"
    "Thin winter FYI"
    "Thin spring FYI"
    "Thicker winter FYI"
    "Thicker spring FYI"
    ];

%% GROUP STATISTICS

N = zeros(5,1);
H_mean = nan(5,1);
T_mean = nan(5,1);
Hs_mean = nan(5,1);
Rho_mean = nan(5,1);
Pred_mean = nan(5,1);
Bias = nan(5,1);
RMSE = nan(5,1);

for k = 1:numel(groups)

    ix = groups{k};

    N(k) = sum(ix);

    if N(k)==0
        continue
    end

    H_mean(k) = mean(hi(ix));
    T_mean(k) = mean(Ti(ix));
    Hs_mean(k) = mean(hs(ix),'omitnan');
    Rho_mean(k) = mean(rho(ix));
    Pred_mean(k) = mean(rho_pred(ix));
    Bias(k) = mean(residual(ix));
    RMSE(k) = sqrt(mean(residual(ix).^2));

end

Summary = table(names,N,H_mean,T_mean,Hs_mean, ...
    Rho_mean,Pred_mean,Bias,RMSE);

disp(' ')
disp('=== GROUP STATISTICS ===')
disp(Summary)

%% INDIVIDUAL THIN-ICE CORES

ix = valid & hi < hi_lim & ...
    ismember(mo,[10 11 12 1 2 3 4 5]);

Details = table( ...
    date(ix),dataset(ix),hi(ix),Ti(ix),hs(ix), ...
    rho(ix),rho_pred(ix),residual(ix), ...
    'VariableNames',{'Date','Dataset','Hi','Ti','Hs', ...
    'Rho_obs','Rho_pred','Residual'});

Details = sortrows(Details,'Date');

disp(' ')
disp('=== INDIVIDUAL THIN FYI CORES ===')
disp(Details)

%% TEMPERATURE-THICKNESS RELATION

ix = valid & ismember(mo,[10 11 12 1 2 3 4 5]);

[R,P] = corrcoef(hi(ix),Ti(ix));

fprintf('\nOctober-May FYI:\n')
fprintf('Thickness-temperature r = %.3f, p = %.4f\n', ...
    R(1,2),P(1,2));

%% DIAGNOSTIC FIGURE (NOT SAVED)

figure('Color','w')
tiledlayout(1,3,'TileSpacing','compact')

nexttile
scatter(hi(ix),Ti(ix),45,mo(ix),'filled')
xlabel('Ice thickness (m)')
ylabel('Ice temperature (°C)')
grid on
box on
colorbar

nexttile
scatter(hi(ix),rho(ix),45,Ti(ix),'filled')
xlabel('Ice thickness (m)')
ylabel('Observed density (kg m^{-3})')
grid on
box on
cb = colorbar;
cb.Label.String = 'Ice temperature (°C)';

nexttile
scatter(rho(ix),rho_pred(ix),45,hi(ix),'filled')
hold on
plot([850 930],[850 930],'k--')
xlabel('Observed density (kg m^{-3})')
ylabel('Predicted density (kg m^{-3})')
axis equal
xlim([850 930])
ylim([850 930])
grid on
box on
cb = colorbar;
cb.Label.String = 'Ice thickness (m)';