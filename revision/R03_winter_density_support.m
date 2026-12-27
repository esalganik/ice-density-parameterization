function R03_winter_density_support
% R03_WINTER_DENSITY_SUPPORT  GRL revision, Comment 1.2.
% Reuse R01/R02 predictions; no refitting. Separate local observations
% from gridded SM-LG predictors. A mismatch does NOT identify product bias:
% subgrid variability and product error cannot be separated from core data.
% Svalbard is included in observational summaries only, not SM-LG fits.
% Diagnostic-freeboard reconstruction uses observed density in its input.
% All output files are under revision/. Run R01 and R02 first.
revisionDir = fileparts(mfilename('fullpath'));
dataDir = fullfile(revisionDir,'data');
resultsDir = fullfile(revisionDir,'results');
figDir = fullfile(revisionDir,'figures');
for folder = {dataDir,resultsDir,figDir}
    if ~isfolder(folder{1}), mkdir(folder{1}); end
end
f1 = fullfile(dataDir,'R01_cross_validation.mat');
f2 = fullfile(dataDir,'R02_snow_model_validation.mat');
assert(isfile(f1) && isfile(f2),'Run R01 and R02 before R03.')
A = load(f1,'P'); B = load(f2,'P','folds');
C = A.P; P = B.P; folds = B.folds;
assert(all(folds.Status=="OK"),'R02 contains unsuccessful folds; inspect before running R03.')
assert(numel(unique(C.InputRow))==height(C),'Duplicate R01 row IDs.')
C = renamevars(C,{'Snow_m','Fitted_kgm3','LOCO_kgm3'}, ...
    {'MeasuredSnow_m','TemperatureFit_kgm3','TemperatureLOCO_kgm3'});
C = C(:,{'InputRow','Dataset','CampaignGroup','Core','Date','Season','IceAge', ...
    'Setting','Lat','Lon','Temperature_C','Thickness_m','MeasuredSnow_m', ...
    'Observed_kgm3','TemperatureFit_kgm3','TemperatureLOCO_kgm3'});
products = ["Measured","ERA5","MERRA2"];
models = ["Thickness","DiagnosticFreeboard"];
pack = C.Setting=="Pack ice";
% Align all six R02 predictions using the original input-table row IDs.
% Require matching identity, date and observed density. Never assume row order.
for s=1:3
    for m=1:2
        Q=P(P.SnowProduct==products(s) & P.Model==models(m),:);
        assert(numel(unique(Q.InputRow))==height(Q),'Duplicate R02 row IDs.')
        [found,j]=ismember(C.InputRow,Q.InputRow);
        assert(isequal(found,pack) && nnz(found)==height(Q), ...
            'R01 and R02 pack-ice row sets differ. Check inputs/filters.')
        assert(all(C.Dataset(found)==Q.Dataset(j(found))) && ...
            all(C.Core(found)==Q.Core(j(found))) && ...
            all(C.Date(found)==Q.Date(j(found))) && ...
            all(abs(C.Observed_kgm3(found)-Q.Observed_kgm3(j(found)))<1e-8), ...
            'R01/R02 observation mismatch.')
        suffix=char(products(s)); prefix=char(models(m));
        if m==1
            C.(['Snow_' suffix '_m'])=align_col(Q.InputSnow_m,found,j);
        else
            C.(['HF_' suffix '_m'])=align_col(Q.DiagnosticFreeboard_m,found,j);
            C.(['HFRaw_' suffix '_m'])=align_col(Q.RawDiagnosticFreeboard_m,found,j);
        end
        C.([prefix '_Fit_' suffix])=align_col(Q.Fitted_kgm3,found,j);
        C.([prefix '_LOCO_' suffix])=align_col(Q.LOCO_kgm3,found,j);
    end
end
C.ERA5MinusLocal_m=C.Snow_ERA5_m-C.MeasuredSnow_m;
C.MERRA2MinusLocal_m=C.Snow_MERRA2_m-C.MeasuredSnow_m;
C.FBResidual_MERRA2=C.DiagnosticFreeboard_LOCO_MERRA2-C.Observed_kgm3;
C.FBResidual_Measured=C.DiagnosticFreeboard_LOCO_Measured-C.Observed_kgm3;
C.FBResidual_ERA5=C.DiagnosticFreeboard_LOCO_ERA5-C.Observed_kgm3;
C=sortrows(C,{'Date','Dataset','Core'});
pack=C.Setting=="Pack ice";
land=~pack;
winter=C.Season=="DJF";
spring=C.Season=="MAM";
fyi=C.IceAge=="FYI";
thin=fyi & C.Thickness_m<0.6;
lowLocal=C.MeasuredSnow_m<0.04 & isfinite(C.MeasuredSnow_m);
% A model-specific low-snow threshold is distinct from the fixed 4 cm
% observational subset used to answer the reviewer.
WinterThin=C(thin & (winter|spring),:);
February=C(thin & month(C.Date)==2 & pack,:);
LowObserved=C(C.Observed_kgm3<900,:);
LowObserved=sortrows(LowObserved,'Observed_kgm3');
LowReconstructed=C(pack & (C.DiagnosticFreeboard_Fit_MERRA2<890 | ...
    C.DiagnosticFreeboard_LOCO_MERRA2<890),:);
LowReconstructed=sortrows(LowReconstructed,'DiagnosticFreeboard_LOCO_MERRA2');
LargeWinterErrors=C(pack & thin & (winter|spring) & abs(C.FBResidual_MERRA2)>=20,:);
LargeWinterErrors=sortrows(LargeWinterErrors,'FBResidual_MERRA2');
% Counts of low measured density by season and setting, with thresholds.
DensityCounts=table();
for setting=["Pack ice","Svalbard landfast"]
    for season=["DJF","MAM","JJA","SON","All"]
        idx=C.Setting==setting;
        if season~="All", idx=idx & C.Season==season; end
        for threshold=[880 890 900]
            use=idx & isfinite(C.Observed_kgm3);
            n=nnz(use); low=nnz(use & C.Observed_kgm3<threshold);
            frac=NaN; if n>0, frac=100*low/n; end
            DensityCounts=[DensityCounts;table(setting,season,threshold,n,low,frac, ...
                'VariableNames',{'Setting','Season','DensityThreshold_kgm3','N','NBelow','PercentBelow'})]; %#ok<AGROW>
        end
    end
end
% Local snow and density contrasts: do not pool landfast and pack ice by default.
LocalSummary=table();
for setting=["Pack ice","Svalbard landfast","All ice"]
    if setting=="Pack ice", ix=pack; elseif setting=="Svalbard landfast", ix=land; else, ix=true(height(C),1); end
    for period=["DJF","DJF_MAM","SON_DJF","All"]
        switch period
            case "DJF", time=winter;
            case "DJF_MAM", time=winter|spring;
            case "SON_DJF", time=C.Season=="SON"|winter;
            otherwise, time=true(height(C),1);
        end
        for hsLimit=[0.02 0.04 0.08]
            for snowClass=["Below","AtOrAbove"]
                base=ix & thin & time & isfinite(C.MeasuredSnow_m);
                if snowClass=="Below", use=base & C.MeasuredSnow_m<hsLimit; else, use=base & C.MeasuredSnow_m>=hsLimit; end
                n=nnz(use);
                LocalSummary=[LocalSummary;table(setting,period,hsLimit,snowClass,n, ...
                    numel(unique(C.CampaignGroup(use))),mean(C.Thickness_m(use),'omitnan'), ...
                    mean(C.MeasuredSnow_m(use),'omitnan'),mean(C.Temperature_C(use),'omitnan'), ...
                    mean(C.Observed_kgm3(use),'omitnan'),min_or_nan(C.Observed_kgm3(use)), ...
                    max_or_nan(C.Observed_kgm3(use)), ...
                    'VariableNames',{'Setting','Period','SnowThreshold_m','SnowClass','N','NCampaigns', ...
                    'MeanThickness_m','MeanSnow_m','MeanTemperature_C','MeanDensity_kgm3','MinDensity_kgm3','MaxDensity_kgm3'})]; %#ok<AGROW>
            end
        end
    end
end
% Local vs gridded snow: 2x2 classification at the SAME physical threshold.
% This is a match-up diagnostic, not validation of the grid-cell mean.
SnowMatch=table();
for period=["DJF","MAM","DJF_MAM","JJA","SON","All"]
    switch period
        case "DJF_MAM", time=winter|spring;
        case "All", time=true(height(C),1);
        otherwise, time=C.Season==period;
    end
    for subset=["AllPack","ThinFYI"]
        base=pack & time;
        if subset=="ThinFYI", base=base & thin; end
        for product=["ERA5","MERRA2"]
            hs=C.(['Snow_' char(product) '_m']);
            use=base & isfinite(hs) & isfinite(C.MeasuredSnow_m);
            for threshold=[0.02 0.04 0.08]
                localLow=C.MeasuredSnow_m<threshold;
                gridLow=hs<threshold;
                for localClass=["Low","Higher"]
                    for gridClass=["Low","Higher"]
                        idx=use & (localLow==(localClass=="Low")) & (gridLow==(gridClass=="Low"));
                        SnowMatch=[SnowMatch;table(period,subset,product,threshold,localClass,gridClass,nnz(idx), ...
                            mean(C.MeasuredSnow_m(idx),'omitnan'),mean(hs(idx),'omitnan'), ...
                            mean(C.Observed_kgm3(idx),'omitnan'),mean(C.Temperature_C(idx),'omitnan'), ...
                            'VariableNames',{'Period','Subset','SnowProduct','Threshold_m','LocalClass','GridClass','N', ...
                            'MeanLocalSnow_m','MeanGridSnow_m','MeanDensity_kgm3','MeanTemperature_C'})]; %#ok<AGROW>
                    end
                end
            end
        end
    end
end
% Low-density reconstructions in each season, fit vs withheld campaign.
ReconstructionCounts=table();
for period=["DJF","MAM","JJA","SON","All"]
    time=C.Season==period; if period=="All", time=true(height(C),1); end
    for product=products
        for evaluation=["Fit","LOCO"]
            y=C.(['DiagnosticFreeboard_' char(evaluation) '_' char(product)]);
            use=pack & time & isfinite(y) & isfinite(C.Observed_kgm3);
            for threshold=[880 890 900]
                obsLow=C.Observed_kgm3<threshold; predLow=y<threshold;
                ReconstructionCounts=[ReconstructionCounts;table(period,product,evaluation,threshold,nnz(use), ...
                    nnz(use & obsLow),nnz(use & predLow),nnz(use & obsLow & predLow), ...
                    nnz(use & ~obsLow & predLow),nnz(use & obsLow & ~predLow), ...
                    'VariableNames',{'Period','SnowProduct','Evaluation','Threshold_kgm3','N','NObservedLow','NReconstructedLow', ...
                    'NBothLow','NReconstructedOnlyLow','NObservedOnlyLow'})]; %#ok<AGROW>
            end
        end
    end
end
writetable(C,fullfile(resultsDir,'R03_all_cores.csv'));
writetable(February,fullfile(resultsDir,'R03_february_thin_FYI.csv'));
writetable(WinterThin,fullfile(resultsDir,'R03_winter_spring_thin_FYI.csv'));
writetable(LowObserved,fullfile(resultsDir,'R03_low_observed_density.csv'));
writetable(LowReconstructed,fullfile(resultsDir,'R03_low_MERRA2_reconstruction.csv'));
writetable(LargeWinterErrors,fullfile(resultsDir,'R03_large_winter_spring_errors.csv'));
writetable(DensityCounts,fullfile(resultsDir,'R03_observed_density_counts.csv'));
writetable(LocalSummary,fullfile(resultsDir,'R03_local_snow_density_summary.csv'));
writetable(SnowMatch,fullfile(resultsDir,'R03_snow_matchup_counts.csv'));
writetable(ReconstructionCounts,fullfile(resultsDir,'R03_reconstruction_counts.csv'));
save(fullfile(dataDir,'R03_winter_density_support.mat'),'C','February','WinterThin','LowObserved', ...
    'LowReconstructed','LargeWinterErrors','DensityCounts','LocalSummary','SnowMatch','ReconstructionCounts');
% One figure for revision diagnostics: local relationships vs gridded inputs.
% Publication response uses no figure from this diagnostic.
% Set to true only for optional exploratory plotting.
makeExtraPlot = false;
if makeExtraPlot
fig=figure('Color','w','Position',[100 100 1100 760],'Visible','off');
tl=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
ax=nexttile(tl); hold(ax,'on');
idx=thin & (winter|spring);
scatter(ax,100*C.MeasuredSnow_m(idx & pack),C.Observed_kgm3(idx & pack),35,[.15 .40 .65],'filled','DisplayName','Pack ice');
scatter(ax,100*C.MeasuredSnow_m(idx & land),C.Observed_kgm3(idx & land),40,[.6 .35 .15],'^','DisplayName','Svalbard landfast');
xline(ax,4,':','HandleVisibility','off'); yline(ax,890,':','HandleVisibility','off');
xlabel(ax,'Local snow thickness (cm)'); ylabel(ax,'Weighed density (kg m^{-3})');
title(ax,'(a) Winter-spring thin FYI'); legend(ax,'Location','best'); box(ax,'on');
for product=["ERA5","MERRA2"]
    ax=nexttile(tl); hold(ax,'on'); hs=C.(['Snow_' char(product) '_m']);
    ix=pack & thin & (winter|spring) & isfinite(hs) & isfinite(C.MeasuredSnow_m);
    scatter(ax,100*C.MeasuredSnow_m(ix & winter),100*hs(ix & winter),35,[.15 .40 .65],'filled','DisplayName','Winter');
    scatter(ax,100*C.MeasuredSnow_m(ix & spring),100*hs(ix & spring),35,[.75 .45 .15],'filled','DisplayName','Spring');
    lim=max([10;100*C.MeasuredSnow_m(ix);100*hs(ix)]); lim=ceil(lim/5)*5;
    plot(ax,[0 lim],[0 lim],'k:','HandleVisibility','off'); xline(ax,4,':','HandleVisibility','off'); yline(ax,4,':','HandleVisibility','off');
    axis(ax,'square'); xlim(ax,[0 lim]); ylim(ax,[0 lim]); xlabel(ax,'Local snow thickness (cm)');
    ylabel(ax,product+" snow thickness (cm)");
    if product=="ERA5", letter='b'; else, letter='c'; end
    title(ax,"("+letter+") Local versus gridded snow"); legend(ax,'Location','best'); box(ax,'on');
end
ax=nexttile(tl); hold(ax,'on'); ix=pack & thin & (winter|spring);
scatter(ax,C.Observed_kgm3(ix),C.DiagnosticFreeboard_LOCO_Measured(ix),35,[.15 .40 .65],'filled','DisplayName','Measured snow');
scatter(ax,C.Observed_kgm3(ix),C.DiagnosticFreeboard_LOCO_MERRA2(ix),40,[.75 .45 .15],'^','DisplayName','MERRA-2 snow');
lim=[850 940]; plot(ax,lim,lim,'k:','HandleVisibility','off'); axis(ax,'square'); xlim(ax,lim); ylim(ax,lim);
xlabel(ax,'Weighed density (kg m^{-3})'); ylabel(ax,'Reconstructed density (kg m^{-3})');
title(ax,'(d) Withheld-campaign diagnostic freeboard'); legend(ax,'Location','best'); box(ax,'on');
exportgraphics(fig,fullfile(figDir,'R03_winter_density_support.png'),'Resolution',300); close(fig)
end
cols={'Dataset','Core','Date','Thickness_m','Temperature_C','MeasuredSnow_m','Snow_ERA5_m','Snow_MERRA2_m', ...
    'Observed_kgm3','DiagnosticFreeboard_LOCO_Measured','DiagnosticFreeboard_LOCO_ERA5','DiagnosticFreeboard_LOCO_MERRA2'};
fprintf('\nR03: February thin pack-ice FYI (local vs gridded snow):\n'); disp(February(:,cols))
fprintf('\nObserved density below 890 kg m^-3, counts by season and setting:\n'); disp(DensityCounts(DensityCounts.DensityThreshold_kgm3==890,:))
fprintf('\nLocal snow comparison, winter-spring thin FYI, 4 cm threshold:\n'); disp(LocalSummary(LocalSummary.Period=="DJF_MAM" & LocalSummary.SnowThreshold_m==0.04,:))
fprintf('\nWinter-spring thin FYI: local vs gridded 4 cm snow classes:\n'); disp(SnowMatch(SnowMatch.Period=="DJF_MAM" & SnowMatch.Subset=="ThinFYI" & SnowMatch.Threshold_m==0.04,:))
fprintf('\nLarge MERRA-2 reconstruction errors (>=20 kg m^-3 absolute) in winter-spring thin FYI:\n'); disp(LargeWinterErrors(:,cols))
fprintf('\nLow MERRA-2 density reconstruction counts (<890 kg m^-3):\n'); disp(ReconstructionCounts(ReconstructionCounts.SnowProduct=="MERRA2" & ReconstructionCounts.Threshold_kgm3==890,:))
fprintf('\nR03 outputs saved under %s\n',revisionDir)
end

function y=align_col(x,found,j)
y=nan(numel(found),1); y(found)=x(j(found));
end
function v=min_or_nan(x)
if isempty(x), v=NaN; else, v=min(x,[],'omitnan'); end
end
function v=max_or_nan(x)
if isempty(x), v=NaN; else, v=max(x,[],'omitnan'); end
end
