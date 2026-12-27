function R02_snow_model_validation
% R02_SNOW_MODEL_VALIDATION  GRL revision, Comment 1.2.
% Conditional leave-one-campaign-out validation of the snow-thickness / ice-
% thickness models and held-out diagnostic-freeboard reconstruction. All
% density anchors prescribed in the original analysis remain fixed. The
% diagnostic freeboard is computed using the observed target density, so
% its reconstruction error is NOT an independent density prediction error.
% Measured-snow thickness-model parameters use the final A08 zero-lower-threshold
% multistart optimizer and are fitted on training records;
% ERA5 and MERRA-2 thresholds are then refitted on training records only.
% The freeboard model retains its original prescribed density branches and
% fits only thresholds, including in the observed-snow case.
% Source: analyze_snow_dependence.m and make_figureS3_snow_dependence_merra.m.
% No original files changed; all outputs under revision/.

revisionDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(revisionDir);
inputFile = fullfile(repoRoot,'data','final','snow_model_matchups_with_models.mat');
assert(isfile(inputFile),'Missing input file: %s',inputFile)
S = load(inputFile,'D'); D = S.D;
required = ["date","core","dataset","ice_age","ice_thickness_m", ...
    "density_lab_kgm3","temperature_C","hs","hs_smlg","hs_merra"];
missing = setdiff(required,string(D.Properties.VariableNames));
assert(isempty(missing),'Missing variables: %s',strjoin(missing,', '))
% Match the original snow-model filter, not the temperature-model filter.
pack = ~contains(lower(string(D.dataset)),"svalbard");
rowID = find(pack); D = D(pack,:);
if ~isdatetime(D.date), D.date = datetime(D.date); end
n = height(D);
dataset = strtrim(string(D.dataset)); campaign = campaign_groups(dataset);
iceAge = upper(strtrim(string(D.ice_age)));
assert(all(ismember(iceAge,["FYI","SYI","MYI","SYI/MYI"])), 'Unexpected ice-age labels.')
ageGroup = repmat("SYI/MYI",n,1); ageGroup(iceAge=="FYI") = "FYI";
seasonNames = ["DJF","MAM","JJA","SON"];
season = repmat("Unknown",n,1); dated = ~isnat(D.date);
season(dated) = reshape(seasonNames(floor(mod(month(D.date(dated)),12)/3)+1),[],1);
hi = D.ice_thickness_m(:); rho = D.density_lab_kgm3(:);
T = D.temperature_C(:);
hs = [D.hs(:),D.hs_smlg(:),D.hs_merra(:)];
products = ["Measured","ERA5","MERRA2"];
models = ["Thickness","DiagnosticFreeboard"];
% Original seasonal snow density and diagnostic freeboard calculation,
% including clipping negative freeboard to zero, separately for each snow
% product. Retain the unclipped value too for later coverage diagnostics.
aug1 = datetime(year(D.date),8,1);
prev = D.date < aug1;
aug1(prev) = datetime(year(D.date(prev))-1,8,1);
rhos = 239.78 + 0.35.*days(D.date-aug1);
hfRaw = hi - (rho.*hi+rhos.*hs)./1024;
hf = max(hfRaw,0); hf(~isfinite(hfRaw)) = NaN;
% Original model constraints and prescribed coefficients.
cfg.hiArgs = {1.1,911,3.5,908.5};
cfg.hiBounds = {[890 915],[1.2 2.3],[890 910]};
cfg.snowBounds = {0,0.03,0.05,0.12};
cfg.hiStart = [857,908,0.015,0.07,1.9,905];
cfg.hfArgs = {0.20,911,0.35,908};
cfg.hfStart = [865,900,0,0.05,0.28];

P = table(); folds = table(); summary = table();
for m = 1:numel(models)
    model = models(m);
    if m == 1, X = repmat(hi,1,3); else, X = hf; end
    eligible = isfinite(X) & isfinite(hs) & isfinite(rho) & isfinite(hi);
    [fit,fitLog] = evaluate_fold(model,X,hs,rho,eligible, ...
        true(n,1),true(n,1),"Fit","All",products,cfg);
    assert(all(fitLog.Status=="OK"),'Full fit failed: %s',strjoin(fitLog.Message(fitLog.Status~="OK"),'; '))
    folds = [folds;fitLog]; %#ok<AGROW>
    cv = nan(n,3);
    groups = unique(campaign);
    for j = 1:numel(groups)
        test = campaign==groups(j);
        [pred,log] = evaluate_fold(model,X,hs,rho,eligible,~test,test, ...
            "LOCO",groups(j),products,cfg);
        cv(test,:) = pred(test,:);
        folds = [folds;log]; %#ok<AGROW>
    end
    for s = 1:numel(products)
        % A long-format table preserves the exact predictor and target for
        % every core and product. Missing predictors stay missing.
        Q = table(repmat(model,n,1),repmat(products(s),n,1),rowID, ...
            dataset,campaign,string(D.core),D.date,season,iceAge,ageGroup, ...
            hi,T,hs(:,1),hs(:,s),rhos,hfRaw(:,s),hf(:,s),rho, ...
            eligible(:,s),fit(:,s),cv(:,s),cv(:,s)-rho, ...
            'VariableNames',{'Model','SnowProduct','InputRow','Dataset', ...
            'CampaignGroup','Core','Date','Season','IceAge','IceAgeGroup', ...
            'Thickness_m','Temperature_C','MeasuredSnow_m','InputSnow_m', ...
            'SnowDensity_kgm3','RawDiagnosticFreeboard_m','DiagnosticFreeboard_m', ...
            'Observed_kgm3','Eligible','Fitted_kgm3','LOCO_kgm3','LOCOResidual_kgm3'});
        P = [P;Q]; %#ok<AGROW>
        hGroup = string(discretize(hi,[0 0.5 1 2 Inf],'categorical', ...
            {'<0.5','0.5-<1','1-<2','>=2'}));
        snowGroup = string(discretize(hs(:,s),[-Inf 0.02 0.04 0.08 Inf], ...
            'categorical',{'<0.02','0.02-<0.04','0.04-<0.08','>=0.08'}));
        % Explicit winter/spring thin-ice subsets (FYI, <0.6 m).
        thin = iceAge=="FYI" & hi<0.6;
        winter = season=="DJF"; spring = season=="MAM";
        keys = {"All",repmat("All",n,1);"Season",season; ...
            "CampaignGroup",campaign;"IceAge",ageGroup; ...
            "Thickness",hGroup;"InputSnow",snowGroup};
        for evaluation = ["Fit","LOCO"]
            if evaluation=="Fit", y=fit(:,s); else, y=cv(:,s); end
            for k=1:size(keys,1)
                labels=keys{k,2}; gg=unique(labels(eligible(:,s)),'stable');
                for z=1:numel(gg)
                    idx=eligible(:,s) & labels==gg(z);
                    summary=[summary;metric_row(model,products(s),evaluation, ...
                        keys{k,1},gg(z),rho,y,idx,campaign)]; %#ok<AGROW>
                end
            end
            subsets = {"ThinFYI_DJF",thin & winter; ...
                "ThinFYI_DJF_MAM",thin & (winter|spring); ...
                "ThinFYI_DJF_MAM_MeasuredSnowLT4cm",thin & (winter|spring) & hs(:,1)<0.04; ...
                "ThinFYI_DJF_MAM_InputSnowLT4cm",thin & (winter|spring) & hs(:,s)<0.04};
            for k=1:size(subsets,1)
                summary=[summary;metric_row(model,products(s),evaluation, ...
                    "TargetSubset",subsets{k,1},rho,y,eligible(:,s)&subsets{k,2},campaign)]; %#ok<AGROW>
            end
        end
    end
end

outData=fullfile(revisionDir,'data'); outResults=fullfile(revisionDir,'results');
outFigures=fullfile(revisionDir,'figures');
for folder={outData,outResults,outFigures}
    if ~isfolder(folder{1}), mkdir(folder{1}); end
end
writetable(P,fullfile(outResults,'R02_core_predictions.csv'));
writetable(folds,fullfile(outResults,'R02_fold_parameters.csv'));
writetable(summary,fullfile(outResults,'R02_metrics.csv'));
feb = P.IceAge=="FYI" & P.Thickness_m<0.6 & month(P.Date)==2;
February = P(feb,:);
writetable(February,fullfile(outResults,'R02_february_thin_FYI.csv'));
save(fullfile(outData,'R02_snow_model_validation.mat'),'P','folds','summary','cfg','February','inputFile');
fprintf('\nR02: pack-ice records before model-specific filtering: %d\n',n)
fprintf('Full-fit parameters (freeboard: P6 unused):\n')
disp(folds(folds.Evaluation=="Fit",:))
fprintf('\nOverall errors (DiagnosticFreeboard = reconstruction, NOT independent prediction):\n')
disp(summary(summary.Grouping=="All",:))
fprintf('\nSeasonal withheld-campaign errors:\n')
disp(summary(summary.Evaluation=="LOCO" & summary.Grouping=="Season",:))
fprintf('\nTarget thin-FYI withheld-campaign errors:\n')
disp(summary(summary.Evaluation=="LOCO" & summary.Grouping=="TargetSubset",:))
fprintf('\nFebruary thin FYI (individual cores):\n')
disp(February(:,{'Model','SnowProduct','Dataset','Core','Thickness_m','Temperature_C', ...
    'MeasuredSnow_m','InputSnow_m','Observed_kgm3','Fitted_kgm3','LOCO_kgm3'}))
if any(folds.Status~="OK")
    warning('Some model folds failed or had no eligible test observations; see fold log.')
    disp(folds(folds.Status~="OK",:))
end

% Compact seasonal residual figure. Each column uses the corresponding
% snow predictor. The bottom row is explicitly labelled reconstruction.
% Publication response uses no figure from this diagnostic.
% Set to true only for optional exploratory plotting.
makeExtraPlot = false;
if makeExtraPlot
f=figure('Color','w','Position',[100 100 1250 700],'Visible','off');
tl=tiledlayout(f,2,3,'TileSpacing','compact','Padding','compact');
allRes=P.LOCOResidual_kgm3; lim=max(10,ceil(max(abs(allRes),[],'omitnan')/5)*5);
for m=1:2
    for s=1:3
        ax=nexttile(tl); hold(ax,'on'); yline(ax,0,':','Color',[.4 .4 .4]);
        base=P.Model==models(m) & P.SnowProduct==products(s);
        ticks=strings(1,4);
        for k=1:4
            e=P.LOCOResidual_kgm3(base & P.Season==seasonNames(k)); e=e(isfinite(e));
            ticks(k)=seasonNames(k)+" ("+numel(e)+")";
            if isempty(e), continue, end
            jitter=zeros(size(e)); if numel(e)>1, jitter=linspace(-.20,.20,numel(e))'; end
            scatter(ax,k+jitter,e,20,[.18 .42 .65],'filled');
            plot(ax,k+[-.26 .26],repmat(mean(e),1,2),'k-','LineWidth',1.6);
        end
        xlim(ax,[.5 4.5]); ylim(ax,[-lim lim]); xticks(ax,1:4); xticklabels(ax,ticks);
        box(ax,'on'); set(ax,'FontSize',10,'TickLabelInterpreter','none');
        if m==1, label="Thickness prediction"; else, label="Diagnostic freeboard reconstruction"; end
        title(ax,products(s)+" / "+label,'FontWeight','normal','Interpreter','none');
        if s==1, ylabel(ax,'Predicted - observed (kg m^{-3})'); end
    end
end
exportgraphics(f,fullfile(outFigures,'R02_seasonal_residuals.png'),'Resolution',300); close(f)
end
fprintf('\nR02 outputs saved under %s\n',revisionDir)
end

function [y,log] = evaluate_fold(model,X,hs,rho,eligible,train,test,evaluation,group,products,cfg)
% Training only at both calibration stages; no full-data fallback.
n=numel(rho); y=nan(n,3); log=table(); pMeasured=[];
for s=1:3
    use=train & eligible(:,s); target=test & eligible(:,s);
    p=nan(1,6); status="OK"; message="";
    try
        assert(nnz(use)>=10,'Fewer than 10 eligible training observations.')
        if s>1, assert(~isempty(pMeasured),'Measured-snow training fit failed.'); end
        if model=="Thickness"
            if s==1
                q=hi_fit_panel1_model(X(use,s),hs(use,s),rho(use),cfg.hiStart, ...
                    cfg.hiArgs{:},cfg.hiBounds{:},cfg.snowBounds{:});
            else
                q=hi_fit_panel2_thresholds_only(X(use,s),hs(use,s),rho(use),pMeasured, ...
                    cfg.hiArgs{:},cfg.snowBounds{:});
            end
            pred=hi_rho_model(q,X(target,s),hs(target,s),cfg.hiArgs{:});
        else
            if s==1, start=cfg.hfStart; else, start=pMeasured; end
            q=hf_fit_thresholds_only(X(use,s),hs(use,s),rho(use),start, ...
                cfg.hfArgs{:},cfg.snowBounds{:});
            pred=hf_rho_model(q,X(target,s),hs(target,s),cfg.hfArgs{:});
        end
        assert(all(isfinite(q)) && q(3)<q(4),'Invalid fitted parameters.')
        assert(all(isfinite(pred)),'Nonfinite predictions.')
        p(1:numel(q))=q;
        if s==1, pMeasured=q; end
        y(target,s)=pred;
        if ~any(target), status="NoTest"; message="No eligible test records"; end
    catch ME
        status="Failed"; message=string(ME.message);
    end
    log=[log;table(model,products(s),evaluation,group,nnz(use),nnz(target), ...
        nnz(isfinite(y(target,s))),status,message,p(1),p(2),p(3),p(4),p(5),p(6), ...
        'VariableNames',{'Model','SnowProduct','Evaluation','WithheldGroup','NTrain','NTest', ...
        'NPredicted','Status','Message','P1','P2','SnowLow_m','SnowHigh_m','P5','P6'})]; %#ok<AGROW>
    fprintf('%s / %s / %s / %s: %d/%d (%s)\n',model,products(s),evaluation,group, ...
        nnz(isfinite(y(target,s))),nnz(target),status)
end
end

function row=metric_row(model,product,evaluation,grouping,group,rho,y,eligible,campaign)
idx=eligible & isfinite(y); n=nnz(idx);
bias=NaN; rmse=NaN; mae=NaN; r2=NaN; obs=NaN; pred=NaN;
if n>0
    e=y(idx)-rho(idx); bias=mean(e); rmse=sqrt(mean(e.^2)); mae=mean(abs(e));
    obs=mean(rho(idx)); pred=mean(y(idx)); sst=sum((rho(idx)-obs).^2);
    if n>1 && sst>0, r2=1-sum(e.^2)/sst; end
end
row=table(model,product,evaluation,grouping,group,nnz(eligible),n, ...
    numel(unique(campaign(idx))),obs,pred,bias,rmse,mae,r2, ...
    'VariableNames',{'Model','SnowProduct','Evaluation','Grouping','Group','NEligible','N', ...
    'NCampaignGroups','MeanObserved_kgm3','MeanPredicted_kgm3','Bias_kgm3','RMSE_kgm3','MAE_kgm3','R2'});
end

% Campaign definitions identical to R01.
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


% Original fit and prediction helpers from analyze_snow_dependence.m.
function [p_opt,RMSE,R2] = hi_fit_panel1_model( ...
    x,hs,rho,p0, ...
    hi_ref_thick,rho_thick_at_ref,hi_thick_high,rho_thick_high_manual, ...
    rho_thick_0_bounds,hi0_low_bounds,rho_low_const_bounds, ...
    hs_low_min,hs_low_max,hs_high_min,hs_high_max,fastBootstrap)
% Fit the full ice-thickness/snow-thickness density model.

opts = optimset('MaxFunEvals',5e4,'MaxIter',5e4,'Display','off');

cost_fun = @(p) sqrt(mean((rho - hi_rho_model( ...
    p,x,hs,hi_ref_thick,rho_thick_at_ref,hi_thick_high,rho_thick_high_manual)).^2)) + ...
    hi_penalty_panel1(p,hi0_low_bounds,rho_low_const_bounds,rho_thick_0_bounds, ...
    hs_low_min,hs_low_max,hs_high_min,hs_high_max);

if nargin<16, fastBootstrap=false; end
p_opt=fit_measured_snow_zero(cost_fun,p0,opts,rho_low_const_bounds, ...
    hi0_low_bounds,rho_thick_0_bounds,hs_high_min,hs_high_max,fastBootstrap);

rho_fit = hi_rho_model( ...
    p_opt,x,hs,hi_ref_thick,rho_thick_at_ref,hi_thick_high,rho_thick_high_manual);

RMSE = sqrt(mean((rho - rho_fit).^2));
R2 = 1 - sum((rho - rho_fit).^2) ./ sum((rho - mean(rho)).^2);

end


function [p_opt,RMSE,R2] = hi_fit_panel2_thresholds_only( ...
    x,hs,rho,p_fixed, ...
    hi_ref_thick,rho_thick_at_ref,hi_thick_high,rho_thick_high_manual, ...
    hs_low_min,hs_low_max,hs_high_min,hs_high_max)
% Refit only snow-thickness transition thresholds for SM-LG snow input.

opts = optimset('MaxFunEvals',5e4,'MaxIter',5e4,'Display','off');

q0 = p_fixed(3:4);

cost_fun = @(q) sqrt(mean((rho - hi_rho_model( ...
    hi_replace_thresholds(p_fixed,q),x,hs,hi_ref_thick,rho_thick_at_ref,hi_thick_high,rho_thick_high_manual)).^2)) + ...
    hi_penalty_thresholds(q,hs_low_min,hs_low_max,hs_high_min,hs_high_max);

q_opt = fminsearch(cost_fun,q0,opts);

q_opt(1) = min(max(q_opt(1),hs_low_min),hs_low_max);
q_opt(2) = min(max(q_opt(2),hs_high_min),hs_high_max);

if q_opt(1) > q_opt(2) - 0.005
    q_opt(2) = min(max(q_opt(1) + 0.005,hs_high_min),hs_high_max);
    q_opt(1) = min(q_opt(1),q_opt(2) - 0.005);
    q_opt(1) = min(max(q_opt(1),hs_low_min),hs_low_max);
end

p_opt = hi_replace_thresholds(p_fixed,q_opt);

rho_fit = hi_rho_model( ...
    p_opt,x,hs,hi_ref_thick,rho_thick_at_ref,hi_thick_high,rho_thick_high_manual);

RMSE = sqrt(mean((rho - rho_fit).^2));
R2 = 1 - sum((rho - rho_fit).^2) ./ sum((rho - mean(rho)).^2);

end


function p = hi_replace_thresholds(p,q)

p = p(:).';
p(3) = q(1);
p(4) = q(2);

end


function rho_m = hi_rho_model( ...
    p,x,hs,hi_ref_thick,rho_thick_at_ref,hi_thick_high,rho_thick_high_manual)
% Evaluate the ice-thickness/snow-thickness density parameterization.

rho_low_0 = p(1);
rho_low_const = p(2);
hs_low = p(3);
hs_high = p(4);
hi0_low = p(5);
rho_thick_0 = p(6);

rho_low = rho_low_0 + ...
    (rho_low_const - rho_low_0) .* min(max(x ./ hi0_low,0),1);

rho_thick = nan(size(x));

idx1 = x <= hi_ref_thick;
rho_thick(idx1) = rho_thick_0 + ...
    (rho_thick_at_ref - rho_thick_0) .* x(idx1) ./ hi_ref_thick;

idx2 = x > hi_ref_thick;
rho_thick(idx2) = rho_thick_at_ref + ...
    (rho_thick_high_manual - rho_thick_at_ref) .* ...
    (x(idx2) - hi_ref_thick) ./ (hi_thick_high - hi_ref_thick);

denom = max(hs_high - hs_low,1e-6);
w = min(max((hs - hs_low) ./ denom,0),1);

rho_m = (1 - w).*rho_low + w.*rho_thick;

end


function penalty = hi_penalty_panel1(p,hi0_low_bounds,rho_low_const_bounds,rho_thick_0_bounds, ...
    hs_low_min,hs_low_max,hs_high_min,hs_high_max)
% Penalize parameter values outside physically plausible bounds during unconstrained fminsearch optimization.

rho_low_0 = p(1);
rho_low_const = p(2);
hs_low = p(3);
hs_high = p(4);
hi0_low = p(5);
rho_thick_0 = p(6);

penalty = 0;

penalty = penalty + 1e6*max(0,830-rho_low_0).^2;
penalty = penalty + 1e6*max(0,rho_low_0-900).^2;

penalty = penalty + 1e6*max(0,rho_low_const_bounds(1)-rho_low_const).^2;
penalty = penalty + 1e6*max(0,rho_low_const-rho_low_const_bounds(2)).^2;

penalty = penalty + hi_penalty_thresholds([hs_low hs_high], ...
    hs_low_min,hs_low_max,hs_high_min,hs_high_max);

penalty = penalty + 1e6*max(0,hi0_low_bounds(1)-hi0_low).^2;
penalty = penalty + 1e6*max(0,hi0_low-hi0_low_bounds(2)).^2;

penalty = penalty + 1e6*max(0,rho_thick_0_bounds(1)-rho_thick_0).^2;
penalty = penalty + 1e6*max(0,rho_thick_0-rho_thick_0_bounds(2)).^2;

end


function penalty = hi_penalty_thresholds(q,hs_low_min,hs_low_max,hs_high_min,hs_high_max)
% Penalize parameter values outside physically plausible bounds during unconstrained fminsearch optimization.

hs_low = q(1);
hs_high = q(2);

penalty = 0;
penalty = penalty + 1e6*max(0,hs_low_min-hs_low).^2;
penalty = penalty + 1e6*max(0,hs_low-hs_low_max).^2;
penalty = penalty + 1e6*max(0,hs_high_min-hs_high).^2;
penalty = penalty + 1e6*max(0,hs_high-hs_high_max).^2;
penalty = penalty + 1e6*max(0,hs_low-hs_high+0.005).^2;

end


function [p_opt,RMSE,R2] = hf_fit_thresholds_only( ...
    x,hs,rho,p_fixed, ...
    hf_ref_thick,rho_thick_const,hf_thick_high,rho_thick_high_manual, ...
    hs_low_min,hs_low_max,hs_high_min,hs_high_max)

opts = optimset('MaxFunEvals',5e4,'MaxIter',5e4,'Display','off');

q0 = p_fixed(3:4);

cost_fun = @(q) sqrt(mean((rho - hf_rho_model( ...
    hf_replace_thresholds(p_fixed,q),x,hs,hf_ref_thick,rho_thick_const,hf_thick_high,rho_thick_high_manual)).^2)) + ...
    hf_penalty_thresholds(q,hs_low_min,hs_low_max,hs_high_min,hs_high_max);

q_opt = fminsearch(cost_fun,q0,opts);
q_opt = hf_clip_thresholds(q_opt,hs_low_min,hs_low_max,hs_high_min,hs_high_max);

p_opt = hf_replace_thresholds(p_fixed,q_opt);

rho_fit = hf_rho_model(p_opt,x,hs,hf_ref_thick,rho_thick_const,hf_thick_high,rho_thick_high_manual);

RMSE = sqrt(mean((rho - rho_fit).^2));
R2 = 1 - sum((rho - rho_fit).^2) ./ sum((rho - mean(rho)).^2);

end


function p = hf_replace_thresholds(p,q)

p = p(:).';
p(3) = q(1);
p(4) = q(2);

end


function q = hf_clip_thresholds(q,hs_low_min,hs_low_max,hs_high_min,hs_high_max)

q(1) = min(max(q(1),hs_low_min),hs_low_max);
q(2) = min(max(q(2),hs_high_min),hs_high_max);

if q(1) > q(2) - 0.005
    q(2) = min(max(q(1) + 0.005,hs_high_min),hs_high_max);
    q(1) = min(q(1),q(2) - 0.005);
    q(1) = min(max(q(1),hs_low_min),hs_low_max);
end

end


function rho_m = hf_rho_model(p,x,hs,hf_ref_thick,rho_thick_const,hf_thick_high,rho_thick_high_manual)
% Evaluate the freeboard/snow-thickness density parameterization.

rho_low_0 = p(1);
rho_low_const = p(2);
hs_low = p(3);
hs_high = p(4);
hf0_low = p(5);

rho_low = rho_low_0 + ...
    (rho_low_const - rho_low_0) .* min(max(x ./ hf0_low,0),1);

rho_thick = rho_thick_const .* ones(size(x));

idx = x > hf_ref_thick;
rho_thick(idx) = rho_thick_const + ...
    (rho_thick_high_manual - rho_thick_const) .* ...
    min(max((x(idx) - hf_ref_thick) ./ (hf_thick_high - hf_ref_thick),0),1);

denom = max(hs_high - hs_low,1e-6);
w = min(max((hs - hs_low) ./ denom,0),1);

rho_m = (1 - w).*rho_low + w.*rho_thick;

end


function penalty = hf_penalty_thresholds(q,hs_low_min,hs_low_max,hs_high_min,hs_high_max)

hs_low = q(1);
hs_high = q(2);

penalty = 0;
penalty = penalty + 1e6*max(0,hs_low_min-hs_low).^2;
penalty = penalty + 1e6*max(0,hs_low-hs_low_max).^2;
penalty = penalty + 1e6*max(0,hs_high_min-hs_high).^2;
penalty = penalty + 1e6*max(0,hs_high-hs_high_max).^2;
penalty = penalty + 1e6*max(0,hs_low-hs_high+0.005).^2;

end


