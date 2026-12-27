
function R34_satellite_campaign_validation
% R34 - Campaign-withheld validation with actual CryoSat-2 predictors.
%
% Entire campaigns are excluded from parameter calibration.
% Density branches are refitted using training-only hybrid
% diagnostic freeboard and MERRA-2 SM-LG snow.
% The satellite snow threshold is then optimized using only
% matched satellite observations from training campaigns.
% Final evaluation uses satellite predictors of the held-out
% campaign, independently of its measured density.
%
% This is a new freeboard-space refitting sensitivity test.
% The snow-covered freeboard slope and its breakpoints remain
% prescribed. It is not an exact rerun of the production fit.
%
% Input:
%   revision/results/R07_core_matchups.csv
%
% Outputs:
%   revision/results/R34_LOCO_predictions.csv
%   revision/results/R34_LOCO_metrics.csv
%   revision/results/R34_LOCO_folds.csv
%   revision/figures/R34_LOCO_comparison.png

root = fileparts(mfilename('fullpath'));
res = fullfile(root,'results');
fig = fullfile(root,'figures');

if ~isfolder(res), mkdir(res); end
if ~isfolder(fig), mkdir(fig); end

Q = readtable(fullfile(res,'R07_core_matchups.csv'), ...
    'TextType','string');

required = {'CampaignGroup','Observed_kgm3', ...
    'HybridFB_m','CoreGridSnow_m', ...
    'SatFB_m','SatSnow_m','Satellite9', ...
    'IceAge','Season','Valid','InputRow'};

assert(all(ismember(required,Q.Properties.VariableNames)), ...
    'Missing columns in R07_core_matchups.csv.');

% ------------------------------------------------------------
% 1. Select calibration and evaluation observations
% ------------------------------------------------------------

campaign = string(Q.CampaignGroup);
rho = double(Q.Observed_kgm3);

% Training predictors: hydrostatically derived freeboard
% using measured core density, plus gridded MERRA-2 snow.
% This coupling is confined to the training set.
xTrain = double(Q.HybridFB_m);
sTrain = double(Q.CoreGridSnow_m);

% Independent satellite predictors for evaluation.
xSat = double(Q.SatFB_m);
sSat = double(Q.SatSnow_m);

if islogical(Q.Valid)
    valid = Q.Valid;
elseif isnumeric(Q.Valid)
    valid = Q.Valid == 1;
else
    valid = strcmpi(string(Q.Valid),'true') | ...
            string(Q.Valid) == "1";
end

eligible = isfinite(rho) & ...
    isfinite(xTrain) & ...
    isfinite(sTrain) & sTrain >= 0 & ...
    campaign ~= "";

matched = eligible & valid & ...
    isfinite(xSat) & ...
    isfinite(sSat) & sSat >= 0;

groups = unique(campaign(matched),'stable');
ng = numel(groups);
n = height(Q);

fprintf('\nR34: %d calibration-eligible cores\n', ...
    nnz(eligible));
fprintf('R34: %d valid satellite matchups\n', ...
    nnz(matched));
fprintf('Campaigns with satellite matchups: %d\n',ng);

assert(nnz(matched)==85, ...
    'Expected 85 satellite matchups. Check R07.');
assert(ng>=2,'Insufficient campaign groups.');

% ------------------------------------------------------------
% 2. Prepare predictions
% ------------------------------------------------------------

predCV = nan(n,1);
thresholdCV = nan(n,1);

Folds = table();

% Bounds for refitted coefficients:
% [rho_low0, rho_lowPlateau, hf_lowBreakpoint,
%  rho_high0, hybridSnowThreshold]
lo = [840 885 0.18 900 0.04];
hi = [895 915 0.38 925 0.15];

% Published values as starting point, not fixed coefficients.
p0 = [865 900 0.28 911 0.09];

% ------------------------------------------------------------
% 3. Leave one entire campaign out
% ------------------------------------------------------------

for k = 1:ng

    withheld = groups(k);

    train = eligible & campaign ~= withheld;
    test = matched & campaign == withheld;

    % Satellite threshold calibration also excludes the
    % entire held-out campaign.
    trainSat = matched & campaign ~= withheld;

    fprintf('\n[%d/%d] Withholding %s\n', ...
        k,ng,withheld);
    fprintf('  Training cores: %d\n',nnz(train));
    fprintf('  Training satellite matchups: %d\n', ...
        nnz(trainSat));
    fprintf('  Held-out satellite cores: %d\n',nnz(test));

    assert(nnz(train)>=30, ...
        'Too few calibration observations.');
    assert(nnz(trainSat)>=15, ...
        'Too few training satellite matchups.');

    % Stage A: refit density branch parameters and hybrid
    % snow threshold using ONLY non-withheld campaigns.
    p = fit_branches( ...
        xTrain(train),sTrain(train),rho(train), ...
        p0,lo,hi);

    % Stage B: select the satellite-scale snow threshold
    % on training campaigns only. Density branches fixed
    % at the Stage A training-only estimates.
    objective = @(h) mean( ...
        (rho(trainSat) - predict_density( ...
        p,xSat(trainSat),sSat(trainSat),h)).^2);

    hOpt = fminbnd(objective,0.04,0.15);

    % Stage C: evaluate actual satellite predictors for
    % the entirely withheld campaign.
    prediction = predict_density( ...
        p,xSat(test),sSat(test),hOpt);

    predCV(test) = prediction;
    thresholdCV(test) = hOpt;

    e = prediction-rho(test);

    foldRMSE = sqrt(mean(e.^2));
    foldBias = mean(e);

    fprintf('  Density parameters: ');
    fprintf('%.3f ',p);
    fprintf('\n  Satellite snow threshold: %.2f cm\n', ...
        100*hOpt);
    fprintf('  Held-out RMSE: %.2f kg/m3\n',foldRMSE);
    fprintf('  Held-out bias: %+.2f kg/m3\n',foldBias);

    % Record every fitted coefficient for reproducibility.
    row = table(withheld,nnz(train),nnz(trainSat), ...
        nnz(test),p(1),p(2),p(3),p(4),p(5),hOpt, ...
        foldRMSE,foldBias, ...
        'VariableNames',{'WithheldCampaign', ...
        'NTrain','NTrainSatellite','NTest', ...
        'LowDensity0','LowDensityPlateau', ...
        'LowFreeboardBreakpoint_m','HighDensity0', ...
        'HybridSnowThreshold_m','SatelliteSnowThreshold_m', ...
        'RMSE_kgm3','Bias_kgm3'});

    Folds = [Folds;row]; %#ok<AGROW>
end

assert(all(isfinite(predCV(matched))), ...
    'Incomplete withheld-campaign predictions.');

% ------------------------------------------------------------
% 4. Construct common comparison table
% ------------------------------------------------------------

D = Q(matched,:);

obs = double(D.Observed_kgm3);
sat = predCV(matched);
published = double(D.Satellite9);

age = upper(strtrim(string(D.IceAge)));
fyi = age=="FYI";
older = ismember(age,["SYI","MYI","SYI/MYI"]);

assert(all(fyi|older),'Unknown ice-age category.');

A2010 = nan(height(D),1);
A2010(fyi) = 916.7;
A2010(older) = 882;

J2022 = 72.0*exp(-3.7*double(D.SatFB_m))+881.8;
Fixed917 = 916.7*ones(height(D),1);

P = table( ...
    D.InputRow,string(D.CampaignGroup), ...
    string(D.Season),age,obs, ...
    double(D.SatFB_m),double(D.SatSnow_m), ...
    thresholdCV(matched), ...
    sat,published,A2010,J2022,Fixed917, ...
    'VariableNames',{'InputRow','Campaign','Season', ...
    'IceAge','Observed_kgm3','SatFB_m','SatSnow_m', ...
    'FittedThreshold_m','S2026_LOCO', ...
    'S2026_Published','A2010','J2022','Fixed917'});

writetable(P, ...
    fullfile(res,'R34_LOCO_predictions.csv'));

writetable(Folds, ...
    fullfile(res,'R34_LOCO_folds.csv'));

% ------------------------------------------------------------
% 5. Pooled, seasonal, ice-age and campaign statistics
% ------------------------------------------------------------

models = ["S2026_LOCO","S2026_Published", ...
    "A2010","J2022","Fixed917"];

pred = [sat,published,A2010,J2022,Fixed917];

M = table();

season = string(P.Season);
camp = string(P.Campaign);

categories = ["All";"FYI";"SYI/MYI"; ...
    "DJF";"MAM";"JJA";"SON";groups];

for g = 1:numel(categories)

    label = categories(g);

    if label=="All"
        idx = true(height(P),1);
        grouping = "All";
    elseif label=="FYI"
        idx = fyi;
        grouping = "IceAge";
    elseif label=="SYI/MYI"
        idx = older;
        grouping = "IceAge";
    elseif ismember(label,["DJF","MAM","JJA","SON"])
        idx = season==label;
        grouping = "Season";
    else
        idx = camp==label;
        grouping = "Campaign";
    end

    if ~any(idx), continue; end

    for j = 1:numel(models)

        e = pred(idx,j)-obs(idx);

        row = table( ...
            grouping,label,models(j),nnz(idx), ...
            mean(e),sqrt(mean(e.^2)),mean(abs(e)), ...
            'VariableNames',{'Grouping','Group','Model', ...
            'N','Bias_kgm3','RMSE_kgm3','MAE_kgm3'});

        M = [M;row]; %#ok<AGROW>
    end
end

writetable(M, ...
    fullfile(res,'R34_LOCO_metrics.csv'));

% ------------------------------------------------------------
% 6. Print pooled and campaign-balanced statistics
% ------------------------------------------------------------

fprintf('\n=== Overall comparison ===\n');
disp(M(M.Grouping=="All",:));

fprintf('\n=== Campaign-balanced RMSE ===\n');

for j = 1:numel(models)
    mse = nan(ng,1);

    for k = 1:ng
        idx = camp==groups(k);
        e = pred(idx,j)-obs(idx);
        mse(k) = mean(e.^2);
    end

    fprintf('%-20s pooled %.2f / campaign-balanced %.2f\n', ...
        models(j), ...
        sqrt(mean((pred(:,j)-obs).^2)), ...
        sqrt(mean(mse)));
end

% ------------------------------------------------------------
% Publication response uses no figure from this diagnostic.
% Set to true only for optional exploratory plotting.
makeExtraPlot = false;
if makeExtraPlot
% 7. Figure: same cores, different density prescriptions
% ------------------------------------------------------------

rmse = sqrt(mean((pred-obs).^2,1));

f = figure('Color','w', ...
    'Position',[100 100 1100 480], ...
    'Visible','off');

tiledlayout(1,2,'TileSpacing','compact', ...
    'Padding','compact');

nexttile;
bar(rmse,'FaceColor',[0.45 0.55 0.65]);
ylabel('Density RMSE (kg m^{-3})');
xticks(1:numel(models));
xticklabels(models);
xtickangle(30);
title('(a) All matched cores');
box on;

nexttile;
hold on;

plot(obs,sat,'o','MarkerSize',5);
plot(obs,published,'.','MarkerSize',9);

lims = [min([obs;sat;published])-5, ...
        max([obs;sat;published])+5];

plot(lims,lims,'k--','LineWidth',1);
xlim(lims); ylim(lims);
axis square;

xlabel('Observed density (kg m^{-3})');
ylabel('Predicted density (kg m^{-3})');
legend('Campaign withheld','Published S2026', ...
    '1:1','Location','best');
title('(b) Satellite density predictions');
box on;

exportgraphics(f, ...
    fullfile(fig,'R34_LOCO_comparison.png'), ...
    'Resolution',300);

close(f);
end

fprintf('\nR34 completed. Outputs saved.\n');

end

% ============================================================
% Local functions
% ============================================================

function p = fit_branches(x,s,y,p0,lo,hi)
% Fit freeboard model using only training campaigns.
% Prescribed high-freeboard branch geometry is retained.
% Bounded coordinates avoid invalid physical parameters.

starts = [
    p0;
    860 900 0.24 910 0.08;
    875 905 0.32 913 0.10
    ];

opts = optimset('Display','off', ...
    'MaxIter',20000,'MaxFunEvals',40000, ...
    'TolX',1e-8,'TolFun',1e-9);

best = Inf;
p = p0;

for k = 1:size(starts,1)

    q0 = min(max(starts(k,:),lo+1e-5),hi-1e-5);

    z0 = log((q0-lo)./(hi-q0));

    cost = @(z) mean( ...
        (y-predict_density( ...
        bounded(z,lo,hi),x,s, ...
        bounded_threshold(z,lo,hi))).^2);

    [z,fval] = fminsearch(cost,z0,opts);

    if isfinite(fval) && fval<best
        best=fval;
        p=bounded(z,lo,hi);
    end
end

assert(isfinite(best), ...
    'Density branch fitting failed.');

end

function p = bounded(z,lo,hi)
% Logistic map from unconstrained to bounded parameters.
z = max(min(z,40),-40);
p = lo+(hi-lo)./(1+exp(-z));
end

function h = bounded_threshold(z,lo,hi)
p = bounded(z,lo,hi);
h = p(5);
end

function rho = predict_density(p,hf,hs,hcrit)
% Freeboard-space model with refitted density levels.
%
% p(1): snow-free density at zero freeboard
% p(2): snow-free high-freeboard density
% p(3): snow-free freeboard breakpoint
% p(4): snow-covered density at low freeboard
% p(5): hybrid snow threshold (when hcrit omitted)
%
% High branch retains prescribed -20 kg/m3/m slope
% from 0.20 to 0.35 m freeboard.

if nargin<4
    hcrit=p(5);
end

hf=max(double(hf),0);
hs=double(hs);

low = p(1)+(p(2)-p(1)).* ...
    min(hf./p(3),1);

high = p(4)-20.* ...
    min(max(hf-0.20,0),0.15);

w = min(max(hs./hcrit,0),1);

rho = (1-w).*low+w.*high;

end
