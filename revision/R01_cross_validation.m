function R01_cross_validation
% R01_CROSS_VALIDATION  GRL revision: Comment 1.2 (temperature-thickness model).
% Reproduce the original fit and test transferability by withholding either
% individual dataset IDs or the original campaign groups (including N-ICE2015).
% Report out-of-fold residuals by season, ice age, thickness, temperature,
% campaign group and dataset. Campaign groups are NOT independent regions.
% The original model and its parameter grid are unchanged. No full-data
% fallback is permitted. Fixed cold-branch anchors are retained, as in the
% original analysis: this is conditional CV of the fitted parameters.
% Run from revision/ or add revision/ to the MATLAB path, then call
% R01_cross_validation. All outputs are written under revision/ only.

revisionDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(revisionDir);
inputFile = fullfile(repoRoot,'data','final','snow_model_matchups_with_models.mat');
assert(isfile(inputFile),'Missing input file: %s',inputFile)
S = load(inputFile,'D');
assert(isfield(S,'D') && istable(S.D),'Input must contain table D.')
D = S.D;
required = ["date","core","dataset","ice_age","temperature_C", ...
    "ice_thickness_m","density_lab_kgm3","lat","lon","hs"];
missing = setdiff(required,string(D.Properties.VariableNames));
assert(isempty(missing),'Missing table variables: %s',strjoin(missing,', '))
if ~isdatetime(D.date), D.date = datetime(D.date); end
valid = ~isnat(D.date) & isfinite(D.temperature_C) & ...
    isfinite(D.density_lab_kgm3) & isfinite(D.ice_thickness_m) & ...
    D.temperature_C < 0 & D.ice_thickness_m > 0;
rowID = find(valid);
D = D(valid,:);
assert(~isempty(D),'No valid observations.')
dataset = strtrim(string(D.dataset));
assert(~any(ismissing(dataset) | dataset == ""),'Missing dataset identifiers.')
campaign = campaign_groups(dataset);
iceAge = upper(strtrim(string(D.ice_age)));
assert(all(ismember(iceAge,["FYI","SYI","MYI","SYI/MYI"])), ...
    'Unexpected ice-age labels. Inspect D.ice_age before grouping.')
oldIce = repmat("SYI/MYI",height(D),1);
oldIce(iceAge == "FYI") = "FYI";
setting = repmat("Pack ice",height(D),1);
setting(campaign == "Svalbard") = "Svalbard landfast";
seasonNames = ["DJF","MAM","JJA","SON"];
season = reshape(seasonNames(floor(mod(month(D.date),12)/3)+1),[],1);
h = D.ice_thickness_m; T = D.temperature_C; rho = D.density_lab_kgm3;
hGroup = discretize(h,[0 0.5 1 2 Inf],'categorical', ...
    {'<0.5','0.5-<1','1-<2','>=2'});
tGroup = discretize(T,[-Inf -5 -2.5 Inf],'categorical', ...
    {'<-5','-5 to <-2.5','>=-2.5'});

% Match analyze_density_model.m and make_cross_validation_table.m exactly.
cfg = struct('h_cold_peak',1.10,'rho_cold_peak',911, ...
    'h_cold_high',3.50,'rho_cold_high',908.5, ...
    'rho_cold_0_grid',905:1:912,'Tcrit_grid',-3:0.05:-2, ...
    'hcrit_warm_grid',1.8:0.1:2.3,'rho_warm_plateau_grid',895:1:905, ...
    'min_n_cold',8,'min_n_warm',8);
args = {cfg.h_cold_peak,cfg.rho_cold_peak,cfg.h_cold_high,cfg.rho_cold_high, ...
    cfg.rho_cold_0_grid,cfg.Tcrit_grid,cfg.rho_warm_plateau_grid, ...
    cfg.hcrit_warm_grid,cfg.min_n_cold,cfg.min_n_warm};
fullFit = fit_fast_fixed_hcrit_model(rho,T,h,args{:});
pFull = fit_parameters(fullFit);
yFull = predict_fast_fixed_hcrit_model(T,h,pFull,args{1:4});
[yDataset,foldDataset] = run_cv(rho,T,h,dataset,"LODO",25,args);
[yCampaign,foldCampaign] = run_cv(rho,T,h,campaign,"LOCO",10,args);
folds = [foldDataset;foldCampaign];

% Preserve original row IDs and predictors so later revision scripts can
% join results unambiguously, even if core names recur across campaigns.
P = table(rowID,dataset,campaign,string(D.core),D.date,season,iceAge,oldIce, ...
    setting,D.lat,D.lon,T,h,D.hs,rho,yFull,yDataset,yCampaign, ...
    'VariableNames',{'InputRow','Dataset','CampaignGroup','Core','Date', ...
    'Season','IceAge','IceAgeGroup','Setting','Lat','Lon','Temperature_C', ...
    'Thickness_m','Snow_m','Observed_kgm3','Fitted_kgm3', ...
    'LODO_kgm3','LOCO_kgm3'});
P.LODOResidual_kgm3 = yDataset-rho;
P.LOCOResidual_kgm3 = yCampaign-rho;

% Report both all observations and pack ice only. Models are trained on
% the original complete sample in both cases; PackIce is an evaluation
% subset, not a separate fit. Report N eligible and N predicted explicitly.
keys = {"All",repmat("All",height(D),1); ...
    "Season",season; "CampaignGroup",campaign; "Dataset",dataset; ...
    "IceAge",oldIce; "Thickness",string(hGroup); ...
    "Temperature",string(tGroup); "Setting",setting};
summary = table();
for model = ["Fit","LODO","LOCO"]
    switch model
        case "Fit", y = yFull;
        case "LODO", y = yDataset;
        case "LOCO", y = yCampaign;
    end
    for subset = ["AllIce","PackIce"]
        use = true(height(D),1);
        if subset == "PackIce", use = setting == "Pack ice"; end
        for k = 1:size(keys,1)
            labels = keys{k,2};
            groups = unique(labels(use),'stable');
            for j = 1:numel(groups)
                idx = use & labels == groups(j);
                summary = [summary; metric_row(model,subset,keys{k,1}, ...
                    groups(j),rho,y,idx,campaign)]; %#ok<AGROW>
            end
        end
    end
end
% Compare with the legacy campaign CV evaluation that omitted N-ICE2015.
% Its observations were still available to train the other campaign folds.
legacy = campaign ~= "N-ICE2015";
summary = [summary; metric_row("LOCO","LegacyNoNICE","All","All", ...
    rho,yCampaign,legacy,campaign)];

outData = fullfile(revisionDir,'data');
outResults = fullfile(revisionDir,'results');
outFigures = fullfile(revisionDir,'figures');
for folder = {outData,outResults,outFigures}
    if ~isfolder(folder{1}), mkdir(folder{1}); end
end
writetable(P,fullfile(outResults,'R01_core_predictions.csv'));
writetable(folds,fullfile(outResults,'R01_cv_folds.csv'));
writetable(summary,fullfile(outResults,'R01_cv_metrics.csv'));
parameters = array2table(pFull,'VariableNames', ...
    {'Tcrit_C','WarmPlateau_kgm3','WarmSlope_kgm3_per_m','WarmHcrit_m','ColdRho0_kgm3'});
writetable(parameters,fullfile(outResults,'R01_full_fit_parameters.csv'));
save(fullfile(outData,'R01_cross_validation.mat'),'P','folds','summary','cfg','pFull','inputFile');

fprintf('\nR01: %d valid records of %d input rows; %d dataset IDs, %d campaign groups.\n', ...
    height(D),numel(valid),numel(unique(dataset)),numel(unique(campaign)))
disp(parameters)
disp(summary(summary.Grouping == "All",:))
fprintf('\nLOCO seasonal statistics (all ice and pack ice only):\n')
disp(summary(summary.Model == "LOCO" & summary.Grouping == "Season",:))
fprintf('\nLOCO campaign-group statistics:\n')
disp(summary(summary.Model == "LOCO" & summary.Subset == "AllIce" & ...
    summary.Grouping == "CampaignGroup",:))
if any(folds.Status ~= "OK")
    warning('Some CV folds failed or were skipped. See R01_cv_folds.csv; no fallback used.')
    disp(folds(folds.Status ~= "OK",:))
end

% One compact residual figure: all individual LOCO predictions, with group
% means. Separate landfast ice in the markers; counts include valid CV only.
% Publication response uses no figure from this diagnostic.
% Set to true only for optional exploratory plotting.
makeExtraPlot = false;
if makeExtraPlot
f = figure('Color','w','Position',[100 100 1150 740],'Visible','off');
tl = tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
res = yCampaign-rho;
residual_panel(nexttile(tl),season,seasonNames,res,setting,'(a) Season');
residual_panel(nexttile(tl),campaign,unique(campaign),res,setting,'(b) Campaign group');
residual_panel(nexttile(tl),oldIce,["FYI","SYI/MYI"],res,setting,'(c) Ice age');
residual_panel(nexttile(tl),string(hGroup),["<0.5","0.5-<1","1-<2",">=2"], ...
    res,setting,'(d) Ice thickness (m)');
exportgraphics(f,fullfile(outFigures,'R01_LOCO_residuals.png'),'Resolution',300);
close(f)
end
fprintf('\nR01 outputs saved under %s\n',revisionDir)
end

function campaign = campaign_groups(dataset)
% Use known dataset IDs from the processing scripts. Never silently omit
% an unknown campaign. SUDARCO and Svalbard are pooled as in original CV.
s = lower(dataset);
campaign = strings(size(s));
campaign(contains(s,'mosaic')) = "MOSAiC";
campaign(contains(s,'nansen')) = "Nansen Legacy";
campaign(contains(s,'gonorth') | contains(s,'go north') | contains(s,'go-north') | contains(s,'go_north')) = "GoNorth";
campaign(contains(s,'sudarco') | contains(s,'sudarko')) = "SUDARCO";
campaign(contains(s,'contrasts')) = "CONTRASTS";
campaign(contains(s,'svalbard') | contains(s,'kongsfjord')) = "Svalbard";
campaign(contains(s,'n-ice') | contains(s,'nice2015')) = "N-ICE2015";
campaign(s=="cirfa22") = "CIRFA22";
assert(~any(campaign == ""),'Unclassified dataset IDs: %s', ...
    strjoin(unique(dataset(campaign == "")),', '))
end

function p = fit_parameters(fit)
p = [fit.Tcrit fit.rho_warm_plateau fit.warm_slope fit.hcrit_warm fit.rho_cold_0];
end

function [y,folds] = run_cv(rho,T,h,labels,method,minTrain,args)
y = nan(size(rho));
groups = unique(labels);
folds = table();
for k = 1:numel(groups)
    test = labels == groups(k); train = ~test;
    p = nan(1,5); status = "OK"; message = "";
    if nnz(train) < minTrain
        status = "Skipped"; message = "Insufficient training records";
    else
        try
            fit = fit_fast_fixed_hcrit_model(rho(train),T(train),h(train),args{:});
            p = fit_parameters(fit);
            pred = predict_fast_fixed_hcrit_model(T(test),h(test),p,args{1:4});
            assert(all(isfinite(pred)),'Nonfinite withheld predictions.')
            y(test) = pred;
        catch ME
            status = "Failed"; message = string(ME.message);
        end
    end
    folds = [folds; table(method,groups(k),nnz(train),nnz(test), ...
        nnz(isfinite(y(test))),status,message,p(1),p(2),p(3),p(4),p(5), ...
        'VariableNames',{'Model','WithheldGroup','NTrain','NTest','NPredicted', ...
        'Status','Message','Tcrit_C','WarmPlateau_kgm3','WarmSlope_kgm3_per_m', ...
        'WarmHcrit_m','ColdRho0_kgm3'})]; %#ok<AGROW>
    fprintf('%s: %-18s  %d/%d predicted (%s)\n',method,groups(k), ...
        nnz(isfinite(y(test))),nnz(test),status)
end
end

function row = metric_row(model,subset,grouping,group,rho,y,eligible,campaign)
idx = eligible & isfinite(y);
n = nnz(idx); nEligible = nnz(eligible);
bias = NaN; rmse = NaN; mae = NaN; r2 = NaN; obs = NaN; pred = NaN;
if n > 0
    e = y(idx)-rho(idx);
    bias = mean(e); rmse = sqrt(mean(e.^2)); mae = mean(abs(e));
    obs = mean(rho(idx)); pred = mean(y(idx));
    sst = sum((rho(idx)-obs).^2);
    if n > 1 && sst > 0, r2 = 1-sum(e.^2)/sst; end
end
row = table(model,subset,grouping,group,nEligible,n, ...
    numel(unique(campaign(idx))),obs,pred,bias,rmse,mae,r2, ...
    'VariableNames',{'Model','Subset','Grouping','Group','NEligible','N', ...
    'NCampaignGroups','MeanObserved_kgm3','MeanPredicted_kgm3', ...
    'Bias_kgm3','RMSE_kgm3','MAE_kgm3','R2'});
end

function residual_panel(ax,labels,groups,res,setting,ttl)
hold(ax,'on'); yline(ax,0,':','Color',[.4 .4 .4]);
ticks = strings(numel(groups),1);
for k = 1:numel(groups)
    idx = find(labels == groups(k) & isfinite(res));
    n = numel(idx); ticks(k) = groups(k) + " (" + n + ")";
    if n == 0, continue, end
    jitter = zeros(n,1);
    if n > 1, jitter = linspace(-.20,.20,n)'; end
    pack = setting(idx) == "Pack ice";
    scatter(ax,k+jitter(pack),res(idx(pack)),25,[.18 .42 .65],'filled');
    scatter(ax,k+jitter(~pack),res(idx(~pack)),32,[.75 .38 .16],'^','filled');
    plot(ax,k+[-.26 .26],repmat(mean(res(idx)),1,2),'k-','LineWidth',1.7);
end
xlim(ax,[.5 numel(groups)+.5]); xticks(ax,1:numel(groups)); xticklabels(ax,ticks);
xtickangle(ax,25); ylabel(ax,'Predicted - observed (kg m^{-3})');
title(ax,ttl,'FontWeight','normal'); box(ax,'on'); set(ax,'FontSize',10,'TickLabelInterpreter','none');
end

% Original temperature-thickness fitting and prediction helpers copied from
% scripts/analysis/analyze_density_model.m without changing their equations.
function fit = fit_fast_fixed_hcrit_model(rho,T,h,h_cold_peak,rho_cold_peak,h_cold_high,rho_cold_high,rho_cold_0_grid,Tcrit_grid,rho_warm_plateau_grid,hcrit_warm_grid,min_n_cold,min_n_warm)
% Grid-search optimization of the temperature-thickness density model.

fit.rmse = inf;
fit.r2 = -inf;
sst = sum((rho - mean(rho,'omitnan')).^2,'omitnan');

for iT = 1:numel(Tcrit_grid)
    Tcrit = Tcrit_grid(iT);

    if sum(T <= Tcrit) < min_n_cold || sum(T > Tcrit) < min_n_warm
        continue
    end

    wT = ones(size(T));
    idxWarm = T > Tcrit;
    wT(idxWarm) = T(idxWarm)./Tcrit;
    wT = max(0,min(1,wT));

    for ih = 1:numel(hcrit_warm_grid)
        hcrit_warm = hcrit_warm_grid(ih);
        he_warm = min(h,hcrit_warm);
        Xh_warm = he_warm - hcrit_warm;

        for ic = 1:numel(rho_cold_0_grid)
            rho_cold_0 = rho_cold_0_grid(ic);
            rhoCold = cold_branch_density(h,rho_cold_0,h_cold_peak,rho_cold_peak,h_cold_high,rho_cold_high);

            for ir = 1:numel(rho_warm_plateau_grid)
                rho_warm_plateau = rho_warm_plateau_grid(ir);
                base = wT.*rhoCold + (1 - wT).*rho_warm_plateau;
                X = (1 - wT).*Xh_warm;

                if all(abs(X) < eps)
                    continue
                end

                warm_slope = X\(rho - base);

                if ~isfinite(warm_slope) || warm_slope < 0
                    continue
                end

                yhat = base + X.*warm_slope;
                rmse = sqrt(mean((rho - yhat).^2,'omitnan'));
                r2 = 1 - sum((rho - yhat).^2,'omitnan')/sst;

                if rmse < fit.rmse
                    fit.rmse = rmse;
                    fit.r2 = r2;
                    fit.Tcrit = Tcrit;
                    fit.rho_warm_plateau = rho_warm_plateau;
                    fit.warm_slope = warm_slope;
                    fit.hcrit_warm = hcrit_warm;
                    fit.rho_cold_0 = rho_cold_0;
                end
            end
        end
    end
end

if ~isfinite(fit.rmse)
    error('No valid model found. Widen Tcrit_grid, hcrit_warm_grid, rho_cold_0_grid, or rho_warm_plateau_grid.')
end
end

function rhohat = predict_fast_fixed_hcrit_model(T,h,p,h_cold_peak,rho_cold_peak,h_cold_high,rho_cold_high)
% Evaluate the fitted density parameterization.

Tcrit = p(1);
rho_warm_plateau = p(2);
warm_slope = p(3);
hcrit_warm = p(4);
rho_cold_0 = p(5);

rhoCold = cold_branch_density(h,rho_cold_0,h_cold_peak,rho_cold_peak,h_cold_high,rho_cold_high);
he_warm = min(h,hcrit_warm);
rhoWarm = rho_warm_plateau + warm_slope.*(he_warm - hcrit_warm);

wT = ones(size(T));
idxWarm = T > Tcrit;
wT(idxWarm) = T(idxWarm)./Tcrit;
wT = max(0,min(1,wT));

rhohat = wT.*rhoCold + (1 - wT).*rhoWarm;
end

function rhoCold = cold_branch_density(h,rho_cold_0,h_cold_peak,rho_cold_peak,h_cold_high,rho_cold_high)

% Piecewise-linear cold-regime density parameterization.
% Density increases to a maximum at h_cold_peak and then decreases
% gradually toward h_cold_high.
rhoCold = nan(size(h));

idx1 = h <= h_cold_peak;
rhoCold(idx1) = rho_cold_0 + ...
    (rho_cold_peak - rho_cold_0).*h(idx1)./h_cold_peak;

idx2 = h > h_cold_peak;
rhoCold(idx2) = rho_cold_peak + ...
    (rho_cold_high - rho_cold_peak).* ...
    (min(h(idx2),h_cold_high) - h_cold_peak)./(h_cold_high - h_cold_peak);
end

