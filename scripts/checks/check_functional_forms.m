clear
clc
close all

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
load(fullfile(repoRoot,'data','final', ...
    'snow_model_matchups_with_models.mat'),'D')

%% DATA

hi = double(D.ice_thickness_m);
Ti = double(D.temperature_C);
rho = double(D.density_lab_kgm3);

dataset = string(D.dataset);

valid = isfinite(hi) & ...
        isfinite(Ti) & ...
        isfinite(rho);

hi = hi(valid);
Ti = Ti(valid);
rho = rho(valid);
dataset = dataset(valid);

% Campaign groups, combining FYI and SYI/MYI

campaign = dataset;

campaign(contains(dataset,"MOSAiC", ...
    'IgnoreCase',true)) = "MOSAiC";

campaign(contains(dataset,"Nansen", ...
    'IgnoreCase',true)) = "Nansen Legacy";

campaign(contains(dataset,"GoNorth", ...
    'IgnoreCase',true)) = "GoNorth";

campaign(contains(dataset,"CONTRASTS", ...
    'IgnoreCase',true)) = "CONTRASTS";

campaign(contains(dataset,"SUDARCO", ...
    'IgnoreCase',true)) = "SUDARCO";

campaign(contains(dataset,"Svalbard", ...
    'IgnoreCase',true)) = "Svalbard";

campaign(contains(dataset,"N-ICE", ...
    'IgnoreCase',true)) = "N-ICE2015";

fprintf('Total observations: %d\n',numel(rho))

disp(groupsummary(table(campaign),'campaign'))

%% MODEL DEFINITIONS
%
% Common density branches:
%
% Warm:
%   rho_w = a + b*min(hi,2.1)
%
% Cold:
%   Existing manuscript formulation
%
% Only the temperature weighting function differs.

models = [
    "Thickness only"
    "Linear"
    "Piecewise"
    "Logistic"
    "Power"
    ];

nModels = numel(models);

% Parameters:
% p(1): warm-branch intercept
% p(2): warm-branch thickness slope
% p(3): transition temperature
% p(4): transition shape parameter

p0 = {
    [860 20]
    [843 26]
    [843 26 2.5]
    [843 26 2.5 0.5]
    [843 26 2.5 1]
    };

lb = {
    [800 0]
    [800 0]
    [800 0 0.5]
    [800 0 0.5 0.1]
    [800 0 0.5 0.25]
    };

ub = {
    [930 60]
    [930 60]
    [930 60 8]
    [930 60 8 4]
    [930 60 8 4]
    };

opt = optimoptions('lsqnonlin', ...
    'Display','off', ...
    'MaxFunctionEvaluations',5000, ...
    'MaxIterations',1000);

%% FULL-DATA FIT

N = numel(rho);

RMSE_fit = nan(nModels,1);
R2_fit = nan(nModels,1);
AICc = nan(nModels,1);
BIC = nan(nModels,1);

P = cell(nModels,1);

pred_fit = nan(N,nModels);
pred_cv = nan(N,nModels);

for m = 1:nModels

    fun = @(p) predict_rho(p,hi,Ti,m)-rho;

    P{m} = lsqnonlin(fun,p0{m}, ...
        lb{m},ub{m},opt);

    pred_fit(:,m) = predict_rho( ...
        P{m},hi,Ti,m);

    e = pred_fit(:,m)-rho;

    RSS = sum(e.^2);
    K = numel(P{m});

    RMSE_fit(m) = sqrt(mean(e.^2));

    R2_fit(m) = 1-RSS/ ...
        sum((rho-mean(rho)).^2);

    AIC = N*log(RSS/N)+2*K;

    AICc(m) = AIC + ...
        2*K*(K+1)/(N-K-1);

    BIC(m) = N*log(RSS/N)+K*log(N);

end

%% LEAVE-ONE-CAMPAIGN-OUT CROSS-VALIDATION

campaigns = unique(campaign);

campaigns(campaigns=="N-ICE2015") = [];

RMSE_campaign = nan(numel(campaigns),nModels);

Bias_campaign = nan(numel(campaigns),nModels);

for c = 1:numel(campaigns)

    test = campaign==campaigns(c);
    train = ~test;

    for m = 1:nModels

        fun = @(p) predict_rho( ...
            p,hi(train),Ti(train),m)-rho(train);

        p = lsqnonlin(fun,p0{m}, ...
            lb{m},ub{m},opt);

        pred_cv(test,m) = predict_rho( ...
            p,hi(test),Ti(test),m);

        e = pred_cv(test,m)-rho(test);

        RMSE_campaign(c,m) = ...
            sqrt(mean(e.^2));

        Bias_campaign(c,m) = mean(e);

    end

end

%% CROSS-VALIDATION STATISTICS

ix = all(isfinite(pred_cv),2);

RMSE_cv = nan(nModels,1);
R2_cv = nan(nModels,1);
Bias_cv = nan(nModels,1);

for m = 1:nModels

    e = pred_cv(ix,m)-rho(ix);

    RMSE_cv(m) = sqrt(mean(e.^2));

    R2_cv(m) = 1-sum(e.^2)/ ...
        sum((rho(ix)-mean(rho(ix))).^2);

    Bias_cv(m) = mean(e);

end

K = cellfun(@numel,P);

Summary = table(models,K,RMSE_fit,R2_fit, ...
    RMSE_cv,R2_cv,Bias_cv,AICc,BIC);

fprintf('\n=== FUNCTIONAL FORM COMPARISON ===\n')
disp(Summary)

fprintf('\n=== CAMPAIGN-SPECIFIC CV RMSE ===\n')

disp(array2table(RMSE_campaign, ...
    'RowNames',cellstr(campaigns), ...
    'VariableNames', ...
    matlab.lang.makeValidName(cellstr(models))))

fprintf('\n=== FITTED PARAMETERS ===\n')

for m = 1:nModels
    fprintf('%s: ',models(m))
    fprintf('%.4f ',P{m})
    fprintf('\n')
end

%% DIAGNOSTIC FIGURE

figure('Color','w', ...
    'Position',[100 100 1300 800])

tiledlayout(2,3, ...
    'TileSpacing','compact', ...
    'Padding','compact')

cc = lines(nModels);

% Highlight piecewise formulation

cc(3,:) = [0 0 0];

Tgrid = linspace(-13,0,300)';

Hgrid = [0.3 1.0 2.0];

%% (a-c) Temperature dependence at fixed thickness

for j = 1:numel(Hgrid)

    nexttile
    hold on

    H = Hgrid(j);

    % Observations near selected thickness

    ixH = abs(hi-H)<=0.25;

    scatter(Ti(ixH),rho(ixH),35, ...
        [0.65 0.65 0.65],'filled', ...
        'HandleVisibility','off')

    for m = 1:nModels

        y = predict_rho(P{m}, ...
            H*ones(size(Tgrid)),Tgrid,m);

        lw = 1.5;

        if m==3
            lw = 2.8;
        end

        plot(Tgrid,y, ...
            'Color',cc(m,:), ...
            'LineWidth',lw)

    end

    xline(-2.5,':', ...
        'HandleVisibility','off')

    xlabel('Ice temperature (°C)')
    ylabel('Density (kg m^{-3})')

    title(sprintf('Ice thickness = %.1f m',H))

    xlim([-13 0])
    ylim([840 940])

    grid on
    box on

    if j==1
        legend(models,'Location','southwest', ...
            'FontSize',8)
    end

end

%% (d) Calibration and cross-validation RMSE

nexttile

bar([RMSE_fit RMSE_cv])

xticks(1:nModels)
xticklabels(models)
xtickangle(25)

ylabel('RMSE (kg m^{-3})')

legend('Calibration','Cross-validation', ...
    'Location','best')

title('Predictive performance')

grid on
box on

%% (e) Information criteria

nexttile

bar([AICc-min(AICc),BIC-min(BIC)])

xticks(1:nModels)
xticklabels(models)
xtickangle(25)

ylabel('\Delta information criterion')

legend('\Delta AICc','\Delta BIC', ...
    'Location','best')

title('Fit versus complexity')

grid on
box on

%% (f) Campaign-level comparison

nexttile

imagesc(RMSE_campaign)

xticks(1:nModels)
xticklabels(models)
xtickangle(25)

yticks(1:numel(campaigns))
yticklabels(campaigns)

cb = colorbar;
cb.Label.String = 'CV RMSE (kg m^{-3})';

for c = 1:numel(campaigns)
    for m = 1:nModels

        text(m,c, ...
            sprintf('%.1f',RMSE_campaign(c,m)), ...
            'HorizontalAlignment','center', ...
            'FontSize',10, ...
            'Color','k')

    end
end

title('Campaign-specific performance')

%% LOCAL PREDICTION FUNCTION

function rho = predict_rho(p,h,T,model)

    % Common warm branch

    rw = p(1)+p(2).*min(h,2.1);

    % Existing cold branch

    rc = 906+5.*min(h./1.1,1) ...
        -max(h-1.1,0);

    % Positive temperature distance from melting

    x = max(-T,0);

    switch model

        case 1
            % Thickness-only baseline

            rho = rw;
            return

        case 2
            % Linear transition across full
            % observed temperature range

            w = min(x./12.5,1);

        case 3
            % Existing piecewise linear structure

            w = min(x./p(3),1);

        case 4
            % Smooth bounded logistic transition
            % Normalized to give w=0 at T=0

            L = 1./(1+exp( ...
                -(x-p(3))./p(4)));

            L0 = 1./(1+exp( ...
                p(3)./p(4)));

            w = (L-L0)./(1-L0);

        case 5
            % Bounded power transition
            % Reduces to piecewise when p(4)=1

            w = min(x./p(3),1).^p(4);

    end

    w = min(max(w,0),1);

    rho = w.*rc+(1-w).*rw;

end