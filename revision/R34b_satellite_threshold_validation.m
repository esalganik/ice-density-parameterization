
function R34b_satellite_threshold_validation
% R34b - Campaign-withheld satellite density validation
%
% Original S2026 freeboard-density branches are fixed.
% Only snow-transition thresholds can be optimized.
%
% Three S2026 versions:
% 1. Fixed9       : published 9-cm satellite threshold.
% 2. HybridFit    : thresholds fitted on training-only
%                   diagnostic/hybrid core predictors.
% 3. SatelliteFit : upper snow threshold fitted on
%                   training-only satellite matchups.
%
% Every evaluated campaign is entirely withheld from
% threshold optimization.
%
% Satellite freeboard errors are not parameterization errors.
% Report satellite/hybrid differences separately.
%
% Input: revision/results/R07_core_matchups.csv

root = fileparts(mfilename('fullpath'));
res = fullfile(root,'results');
figdir = fullfile(root,'figures');

if ~isfolder(res), mkdir(res); end
if ~isfolder(figdir), mkdir(figdir); end

Q = readtable( ...
    fullfile(res,'R07_core_matchups.csv'), ...
    'TextType','string');

required = ["CampaignGroup","Observed_kgm3", ...
    "HybridFB_m","CoreGridSnow_m", ...
    "SatFB_m","SatSnow_m", ...
    "Satellite9","Valid","Season", ...
    "IceAge","InputRow"];

missing = setdiff(required, ...
    string(Q.Properties.VariableNames));

assert(isempty(missing), ...
    'Missing columns: %s',strjoin(missing,', '));

campaign = string(Q.CampaignGroup);
season = string(Q.Season);
age = upper(strtrim(string(Q.IceAge)));

obs = double(Q.Observed_kgm3);

hfHybrid = double(Q.HybridFB_m);
hsHybrid = double(Q.CoreGridSnow_m);

hfSat = double(Q.SatFB_m);
hsSat = double(Q.SatSnow_m);

if islogical(Q.Valid)
    valid = Q.Valid;
elseif isnumeric(Q.Valid)
    valid = Q.Valid == 1;
else
    valid = strcmpi(string(Q.Valid),"true") | ...
            string(Q.Valid)=="1";
end

eligible = isfinite(obs) & ...
    isfinite(hfHybrid) & ...
    isfinite(hsHybrid) & hsHybrid>=0 & ...
    campaign~="";

matched = eligible & valid & ...
    isfinite(hfSat) & ...
    isfinite(hsSat) & hsSat>=0;

assert(nnz(matched)==85, ...
    'Expected 85 satellite-matched cores.');

groups = unique(campaign(matched),'stable');
ng = numel(groups);
n = height(Q);

fprintf('\nR34b: %d calibration cores\n', ...
    nnz(eligible));
fprintf('Satellite matchups: %d\n',nnz(matched));
fprintf('Matched campaigns: %d\n',ng);

% --------------------------------------------------------
% Original model (R02 / manuscript):
%
% Snow-free branch:
%   865 -> 900 kg/m3 for hf = 0 -> 0.28 m.
%
% Snow-covered branch:
%   911 kg/m3 up to hf = 0.20 m,
%   decreasing to 908 at hf = 0.35 m,
%   constant beyond 0.35 m.
%
% Original snow-transition bounds:
%   lower threshold = 0-3 cm,
%   upper threshold = 5-12 cm.
% --------------------------------------------------------

qPublished = [0 0.09];

% Columns:
% 1 = fixed published satellite snow threshold
% 2 = training-only hybrid threshold fit
% 3 = training-only satellite threshold fit

cv = nan(n,3);
qLow = nan(n,3);
qHigh = nan(n,3);

Fold = table();

for k = 1:ng

    withheld = groups(k);

    train = eligible & campaign~=withheld;
    trainSat = matched & campaign~=withheld;
    test = matched & campaign==withheld;

    fprintf('\n[%d/%d] Withholding %s\n', ...
        k,ng,withheld);

    fprintf('  Training cores: %d\n',nnz(train));
    fprintf('  Training satellite matchups: %d\n', ...
        nnz(trainSat));
    fprintf('  Evaluation matchups: %d\n',nnz(test));

    assert(nnz(train)>=10, ...
        'Insufficient training cores.');

    assert(nnz(trainSat)>=10, ...
        'Insufficient training satellite matchups.');

    % ----------------------------------------------------
    % A. Published S2026: no optimization
    % ----------------------------------------------------

    qFixed = qPublished;

    % ----------------------------------------------------
    % B. Original R02-style threshold calibration:
    % both snow thresholds optimized, all density
    % anchors and breakpoints kept fixed.
    %
    % Only non-withheld hybrid training observations
    % enter this optimization.
    % ----------------------------------------------------

    qHybrid = fit_original_thresholds( ...
        hfHybrid(train), ...
        hsHybrid(train), ...
        obs(train));

    % ----------------------------------------------------
    % C. Satellite-space threshold calibration:
    % zero lower threshold, upper threshold optimized.
    %
    % Only non-withheld satellite matchups enter.
    % ----------------------------------------------------

    satelliteCost = @(h) mean( ...
        (predict_rho(hfSat(trainSat), ...
            hsSat(trainSat),[0 h]) ...
        -obs(trainSat)).^2);

    hOpt = fminbnd(satelliteCost,0.05,0.12);

    qSatellite = [0 hOpt];

    qq = [qFixed; qHybrid; qSatellite];

    for j = 1:3

        cv(test,j) = predict_rho( ...
            hfSat(test),hsSat(test),qq(j,:));

        qLow(test,j) = qq(j,1);
        qHigh(test,j) = qq(j,2);

    end

    e = cv(test,:)-obs(test);

    rmse = sqrt(mean(e.^2,1));
    bias = mean(e,1);

    fprintf(['  Snow thresholds (cm):\n' ...
        '    Published : %.2f / %.2f\n' ...
        '    HybridFit : %.2f / %.2f\n' ...
        '    SatFit    : %.2f / %.2f\n'], ...
        100*qFixed,100*qHybrid,100*qSatellite);

    fprintf(['  Withheld RMSE (kg/m3):\n' ...
        '    Fixed9       %.3f\n' ...
        '    HybridFit    %.3f\n' ...
        '    SatelliteFit %.3f\n'],rmse);

    row = table( ...
        withheld,nnz(train),nnz(trainSat), ...
        nnz(test), ...
        qHybrid(1),qHybrid(2),qSatellite(2), ...
        rmse(1),rmse(2),rmse(3), ...
        bias(1),bias(2),bias(3), ...
        'VariableNames',{'WithheldCampaign', ...
        'NTrain','NTrainSatellite','NTest', ...
        'HybridLow_m','HybridHigh_m', ...
        'SatelliteHigh_m', ...
        'RMSE_Fixed9','RMSE_HybridFit', ...
        'RMSE_SatelliteFit', ...
        'Bias_Fixed9','Bias_HybridFit', ...
        'Bias_SatelliteFit'});

    Fold = [Fold;row]; %#ok<AGROW>
end

assert(all(all(isfinite(cv(matched,:)))), ...
    'Incomplete campaign-withheld predictions.');

% --------------------------------------------------------
% Verify that our implementation exactly reproduces R07.
% --------------------------------------------------------

publishedCheck = cv(matched,1);
publishedR07 = double(Q.Satellite9(matched));

maxDifference = max(abs( ...
    publishedCheck-publishedR07));

fprintf('\nPublished-model reproduction: %.3g kg/m3\n', ...
    maxDifference);

assert(maxDifference<1e-8, ...
    'Published S2026 does not reproduce R07.');

% --------------------------------------------------------
% Comparison with existing formulations
% --------------------------------------------------------

idx = find(matched);
D = Q(matched,:);

y = obs(matched);
a = age(matched);
s = season(matched);
c = campaign(matched);

isFYI = a=="FYI";
isOlder = ismember(a,["SYI","MYI","SYI/MYI"]);

assert(all(isFYI|isOlder), ...
    'Unexpected ice-age category.');

A2010 = nan(numel(y),1);
A2010(isFYI) = 916.7;
A2010(isOlder) = 882;

J2022 = 72.0*exp(-3.7*hfSat(matched))+881.8;
Fixed917 = 916.7*ones(numel(y),1);

names = ["S2026_Fixed9", ...
    "S2026_HybridFit", ...
    "S2026_SatelliteFit", ...
    "A2010","J2022","Fixed917"];

pred = [cv(matched,:),A2010,J2022,Fixed917];

% --------------------------------------------------------
% Save predictions
% --------------------------------------------------------

P = table( ...
    D.InputRow,c,s,a,y, ...
    hfSat(matched),hsSat(matched), ...
    hfHybrid(matched),hsHybrid(matched), ...
    qLow(matched,2),qHigh(matched,2), ...
    qHigh(matched,3), ...
    cv(matched,1),cv(matched,2),cv(matched,3), ...
    A2010,J2022,Fixed917, ...
    'VariableNames',{'InputRow','Campaign', ...
    'Season','IceAge','Observed_kgm3', ...
    'SatFB_m','SatSnow_m', ...
    'HybridFB_m','HybridSnow_m', ...
    'HybridLow_m','HybridHigh_m', ...
    'SatelliteHigh_m', ...
    'S2026_Fixed9','S2026_HybridFit', ...
    'S2026_SatelliteFit', ...
    'A2010','J2022','Fixed917'});

writetable(P,fullfile(res, ...
    'R34b_LOCO_predictions.csv'));

writetable(Fold,fullfile(res, ...
    'R34b_LOCO_folds.csv'));

% --------------------------------------------------------
% Pooled, season, ice-age, campaign statistics
% --------------------------------------------------------

M = table();

groupNames = ["All";"FYI";"SYI/MYI"; ...
    "DJF";"MAM";"JJA";"SON";groups];

for g = 1:numel(groupNames)

    label = groupNames(g);

    if label=="All"
        selected = true(numel(y),1);
        grouping = "All";
    elseif label=="FYI"
        selected = isFYI;
        grouping = "IceAge";
    elseif label=="SYI/MYI"
        selected = isOlder;
        grouping = "IceAge";
    elseif ismember(label,["DJF","MAM","JJA","SON"])
        selected = s==label;
        grouping = "Season";
    else
        selected = c==label;
        grouping = "Campaign";
    end

    if ~any(selected), continue; end

    for j = 1:numel(names)

        e = pred(selected,j)-y(selected);

        row = table( ...
            grouping,label,names(j),nnz(selected), ...
            mean(e),sqrt(mean(e.^2)),mean(abs(e)), ...
            'VariableNames',{'Grouping','Group', ...
            'Model','N','Bias_kgm3','RMSE_kgm3', ...
            'MAE_kgm3'});

        M = [M;row]; %#ok<AGROW>
    end
end

writetable(M,fullfile(res, ...
    'R34b_LOCO_metrics.csv'));

fprintf('\n=== Overall comparison ===\n');
disp(M(M.Grouping=="All",:));

fprintf('\n=== Seasonal comparison ===\n');
disp(M(M.Grouping=="Season",:));

% --------------------------------------------------------
% Campaign-balanced RMSE
% --------------------------------------------------------

fprintf('\n=== Campaign-balanced RMSE ===\n');

for j = 1:numel(names)

    mse = nan(ng,1);

    for k = 1:ng
        selected = c==groups(k);
        e = pred(selected,j)-y(selected);
        mse(k) = mean(e.^2);
    end

    fprintf('%-23s pooled %.2f / balanced %.2f\n', ...
        names(j), ...
        sqrt(mean((pred(:,j)-y).^2)), ...
        sqrt(mean(mse)));
end

% --------------------------------------------------------
% Satellite predictor sensitivity
%
% Compare satellite and hybrid freeboards using the SAME
% snow thickness and SAME published density formulation.
%
% This measures sensitivity to the freeboard input alone.
% Hybrid freeboard uses observed core density, so it is
% NOT an independent reference-freeboard validation.
% --------------------------------------------------------

rhoSat = predict_rho( ...
    hfSat(matched),hsSat(matched),qPublished);

rhoHybridFB = predict_rho( ...
    hfHybrid(matched),hsSat(matched),qPublished);

deltaFB = hfSat(matched)-hfHybrid(matched);
deltaRho = rhoSat-rhoHybridFB;

S = table();

for label = ["All","DJF","MAM","JJA","SON"]

    if label=="All"
        selected = true(numel(y),1);
    else
        selected = s==label;
    end

    if ~any(selected), continue; end

    row = table( ...
        label,nnz(selected), ...
        mean(deltaFB(selected)), ...
        sqrt(mean(deltaFB(selected).^2)), ...
        mean(deltaRho(selected)), ...
        sqrt(mean(deltaRho(selected).^2)), ...
        'VariableNames',{'Season','N', ...
        'MeanFreeboardDifference_m', ...
        'RMSFreeboardDifference_m', ...
        'MeanDensityInputEffect_kgm3', ...
        'RMSDensityInputEffect_kgm3'});

    S = [S;row]; %#ok<AGROW>
end

writetable(S,fullfile(res, ...
    'R34b_satellite_input_sensitivity.csv'));

fprintf('\n=== Satellite input sensitivity ===\n');
disp(S);

% --------------------------------------------------------
% Publication response uses no figure from this diagnostic.
% Set to true only for optional exploratory plotting.
makeExtraPlot = false;
if makeExtraPlot
% Figure
% --------------------------------------------------------

f = figure('Color','w', ...
    'Position',[100 100 1200 480], ...
    'Visible','off');

tiledlayout(1,2,'TileSpacing','compact', ...
    'Padding','compact');

nexttile;
rmse = sqrt(mean((pred-y).^2,1));
bar(rmse);
ylabel('Density RMSE (kg m^{-3})');
xticks(1:numel(names));
xticklabels(names);
xtickangle(35);
title('(a) Campaign-withheld comparison');
box on;

nexttile;
hold on;

seasonNames = ["DJF","MAM","JJA","SON"];

for j = 1:3

    values = nan(4,1);

    for k = 1:4
        selected = s==seasonNames(k);

        if any(selected)
            e = pred(selected,j)-y(selected);
            values(k) = sqrt(mean(e.^2));
        end
    end

    plot(1:4,values,'-o','LineWidth',1.5);
end

xticks(1:4);
xticklabels(seasonNames);
ylabel('Density RMSE (kg m^{-3})');
title('(b) Seasonal performance');
legend(names(1:3),'Location','best');
box on;

exportgraphics(f, ...
    fullfile(figdir,'R34b_LOCO_comparison.png'), ...
    'Resolution',300);

close(f);
end

fprintf('\nR34b completed. Outputs saved.\n');

end

% ========================================================
% Original prescribed freeboard-density branches
% ========================================================

function rho = predict_rho(hf,hs,q)

rhoLow0 = 865;
rhoLowPlateau = 900;
hfLowBreakpoint = 0.28;

rhoHigh0 = 911;
hfHighStart = 0.20;
hfHighEnd = 0.35;
rhoHighEnd = 908;

hf = double(hf);
hs = double(hs);

rhoLow = rhoLow0 + ...
    (rhoLowPlateau-rhoLow0).* ...
    min(max(hf./hfLowBreakpoint,0),1);

rhoHigh = rhoHigh0 + ...
    (rhoHighEnd-rhoHigh0).* ...
    min(max((hf-hfHighStart)./ ...
    (hfHighEnd-hfHighStart),0),1);

hsLow = q(1);
hsHigh = q(2);

w = min(max((hs-hsLow)./ ...
    max(hsHigh-hsLow,1e-6),0),1);

rho = (1-w).*rhoLow + w.*rhoHigh;

end

% ========================================================
% Original R02-style snow-threshold optimization
% ========================================================

function q = fit_original_thresholds(hf,hs,rho)

% Same ranges as R02:
% lower snow threshold: 0 to 0.03 m
% upper snow threshold: 0.05 to 0.12 m

q0 = [0 0.09];

opts = optimset( ...
    'Display','off', ...
    'MaxFunEvals',50000, ...
    'MaxIter',50000, ...
    'TolX',1e-10);

cost = @(q) sqrt(mean( ...
    (rho-predict_rho(hf,hs,q)).^2)) ...
    + threshold_penalty(q);

q = fminsearch(cost,q0,opts);

% Same post-fit constraints as R02.
q(1) = min(max(q(1),0),0.03);
q(2) = min(max(q(2),0.05),0.12);

if q(1)>q(2)-0.005
    q(2) = min(max(q(1)+0.005,0.05),0.12);
    q(1) = min(q(1),q(2)-0.005);
    q(1) = min(max(q(1),0),0.03);
end

end

function penalty = threshold_penalty(q)

penalty = 0;

penalty = penalty + 1e6*max(0,-q(1)).^2;
penalty = penalty + 1e6*max(0,q(1)-0.03).^2;

penalty = penalty + 1e6*max(0,0.05-q(2)).^2;
penalty = penalty + 1e6*max(0,q(2)-0.12).^2;

penalty = penalty + ...
    1e6*max(0,q(1)-q(2)+0.005).^2;

end
