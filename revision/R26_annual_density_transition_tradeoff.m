function R26_annual_density_transition_tradeoff(source)
% R26: annual sea-ice density transition and threshold trade-off.
% Save in revision/ and run R26_annual_density_transition_tradeoff.
% Optional: R26_annual_density_transition_tradeoff('MERRA2') or ('ERA5').
% One figure per run, default actual satellite predictors (R07).
% (a) Annual measured density, all Arctic ice ages with valid predictors.
% (b) All ages: measured density vs predictor snow and fixed model range.
% (c) Seasonal and pooled density RMSE vs transition threshold.
% Model range is across observed predictor freeboards, NOT uncertainty.
% All tests retain the density branches; no refitting.
% The fixed rounded 9-cm R07/R14 formulation is used without refitting.
% SM-LG diagnostic freeboards depend on observed core density: reconstruction,
% not independent prediction. Satellite matchups are core-scale comparisons,
% not independent validation of fitted coefficients or regional mean density.
% The thickness-impact calculation isolates density error at a fixed
% hydrostatic numerator, using measured core thickness as the reference.
% It is NOT the actual satellite thickness retrieval error or volume bias.

if nargin < 1 || isempty(source), source = 'Satellite'; end
source = validatestring(source,{'Satellite','MERRA2','ERA5'});
H0 = .09; HI_THIN = .80; RHO_W = 1024;
H_TEST = .25; % Illustrative globally delayed snow transition, no fitting.
SAVE_FIG = true;
revisionDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(revisionDir);
resDir = fullfile(revisionDir,'results');
figDir = fullfile(revisionDir,'figures');
fCore = fullfile(repoRoot,'data','final','snow_model_matchups_with_models.mat');
fR03 = fullfile(resDir,'R03_all_cores.csv');
fR07 = fullfile(resDir,'R07_core_matchups.csv');
assert(isfile(fCore),'Missing core data: %s',fCore);
assert(isfile(fR03),'Missing %s. Run R01-R03 first.',fR03);
assert(isfile(fR07),'Missing %s. Run R07 first.',fR07);

%% Read and check archived results against current core table
S = load(fCore,'D'); D = S.D;
C = read_results(fR03); Q = read_results(fR07);
assert(numel(unique(C.InputRow))==height(C),'Duplicate R03 input rows.');
assert(numel(unique(Q.InputRow))==height(Q),'Duplicate R07 input rows.');
ix = C.InputRow;
assert(all(ix>=1 & ix<=height(D) & ix==fix(ix)),'Invalid R03 row IDs.');
dates = D.date;
if ~isdatetime(dates), dates = datetime(dates); end
assert(all(strtrim(string(D.dataset(ix)))==strtrim(C.Dataset)) && ...
    all(strtrim(string(D.core(ix)))==strtrim(C.Core)) && ...
    all(dates(ix)==C.Date) && ...
    all(abs(D.density_lab_kgm3(ix)-C.Observed_kgm3)<1e-7) && ...
    all(abs(D.ice_thickness_m(ix)-C.Thickness_m)<1e-8) && ...
    all(abs(D.temperature_C(ix)-C.Temperature_C)<1e-8) && ...
    all(abs(D.hs(ix)-C.MeasuredSnow_m)<1e-8), ...
    'R03 differs from current core table. Rebuild R01-R03.');
pack = C.Setting=="Pack ice";
assert(all(abs(D.hs_smlg(ix(pack))-C.Snow_ERA5_m(pack))<1e-8) && ...
    all(abs(D.hs_merra(ix(pack))-C.Snow_MERRA2_m(pack))<1e-8), ...
    'SM-LG snow inputs differ from R03. Rebuild R02-R03.');
[found,j] = ismember(C.InputRow,Q.InputRow);
assert(isequal(found,pack),'R07 and R03 Arctic core row sets differ.');
assert(all(C.Dataset(found)==Q.Dataset(j(found))) && ...
    all(C.Core(found)==Q.Core(j(found))) && ...
    all(C.Date(found)==Q.Date(j(found))) && ...
    all(abs(C.Observed_kgm3(found)-Q.Observed_kgm3(j(found)))<1e-7) && ...
    all(abs(C.Thickness_m(found)-Q.Thickness_m(j(found)))<1e-8) && ...
    all(abs(C.MeasuredSnow_m(found)-Q.MeasuredSnow_m(j(found)))<1e-8), ...
    'R07 core identities or observations differ. Rebuild R07.');
C.SatelliteValid = false(height(C),1);
C.SatelliteValid(found) = Q.Valid(j(found))~=0;
fields = {'Satellite9','SatSnow_m','SatFB_m','CellTimeGroup'};
for k=1:numel(fields)
    v = fields{k}; C.(v) = nan(height(C),1);
    C.(v)(found) = Q.(v)(j(found));
end

%% Define populations and select one predictor source
rho = C.Observed_kgm3; hi = C.Thickness_m; T = C.Temperature_C;
base = pack & isfinite(rho) & isfinite(hi) & hi>0 & ...
    isfinite(T) & T<0 & isfinite(C.MeasuredSnow_m) & ...
    C.MeasuredSnow_m>=0 & ~isnat(C.Date);
fyi = C.IceAge=="FYI";
older = ismember(C.IceAge,["SYI","MYI","SYI/MYI"]);
assert(all(fyi(base)|older(base)),'Unexpected ice-age label.');
thin = hi<=HI_THIN;
m = month(C.Date);
x = mod(m-6,12)+1+(day(C.Date)-.5)./eomday(year(C.Date),m);
period = 3*ones(height(C),1);
period(ismember(m,[6 7 8 9])) = 1;
period(ismember(m,[10 11])) = 2;
periodNames = ["Jun-Sep","Oct-Nov","Dec-May"];
months = {'Jun','Jul','Aug','Sep','Oct','Nov','Dec','Jan','Feb','Mar','Apr','May'};

switch source
    case 'Satellite'
        fb = C.SatFB_m; hs = C.SatSnow_m;
        q = base & C.SatelliteValid;
        snowLabel = 'Satellite-product snow thickness (cm)';
        sourceLabel = 'Satellite predictors';
    case 'MERRA2'
        fb = C.HF_MERRA2_m; hs = C.Snow_MERRA2_m;
        q = base;
        snowLabel = 'SM-LG MERRA-2 snow thickness (cm)';
        sourceLabel = 'Diagnostic freeboard + SM-LG MERRA-2';
    case 'ERA5'
        fb = C.HF_ERA5_m; hs = C.Snow_ERA5_m;
        q = base;
        snowLabel = 'SM-LG ERA5 snow thickness (cm)';
        sourceLabel = 'Diagnostic freeboard + SM-LG ERA5';
end
q = q & isfinite(fb) & isfinite(hs) & hs>=0;
assert(any(q),'No valid observations for chosen predictor source.');
pred = estimate(fb,hs,H0);
if strcmp(source,'Satellite')
    assert(all(abs(pred(q)-C.Satellite9(q))<1e-7), ...
        'Fixed rounded equation does not reproduce R07 Satellite9.');
end
pB = q & fyi & thin;
pC = q & fyi;
assert(any(pB),'No thin FYI selected.');
assert(all(arrayfun(@(k) any(pC & period==k),1:3)), ...
    'At least one seasonal FYI group is empty.');

%% Quantify seasonal transition and branch occupancy
% Summary retains ALL age groups, with FYI-only values used in panel (c).
Season = table();
for a=1:3
    if a==1, age=q; ageName="All ice";
    elseif a==2, age=q&fyi; ageName="FYI";
    else, age=q&older; ageName="Older ice"; end
    for k=1:3
        use=age & period==k;
        if ~any(use), continue; end
        e=pred(use)-rho(use);
        row=table(string(source),ageName,periodNames(k),nnz(use), ...
            mean(rho(use)),std(rho(use)),mean(pred(use)),std(pred(use)), ...
            mean(e),sqrt(mean(e.^2)),100*mean(hs(use)>=H0), ...
            mean(hi(use)),mean(T(use)),100*mean(hs(use)), ...
            'VariableNames',{'Source','IceAge','Period','N','ObservedMean', ...
            'ObservedSD','ModelMean','ModelSD','Bias','RMSE','Covered_pct', ...
            'MeanThickness_m','MeanTemperature_C','MeanSnow_cm'});
        Season=[Season;row]; %#ok<AGROW>
    end
end
fprintf('\n=== SEASONAL DENSITY AND SNOW-BRANCH OCCUPANCY: %s ===\n',sourceLabel);
disp(Season);
for a=["All ice","FYI"]
    s=Season(Season.IceAge==a,:);
    su=s(s.Period=="Jun-Sep",:); wi=s(s.Period=="Dec-May",:);
    if height(su)==1 && height(wi)==1
        fprintf('%s: summer-to-winter density contrast: observed %.1f, model %.1f kg m^-3\n', ...
            char(a),wi.ObservedMean-su.ObservedMean,wi.ModelMean-su.ModelMean);
    end
end
fprintf('\nPanel (b) thin FYI counts (Jun-Sep, Oct-Nov, Dec-May): %d / %d / %d\n', ...
    nnz(pB&period==1),nnz(pB&period==2),nnz(pB&period==3));

%% Density-only equivalent thickness error: exploratory sensitivity
% Hydrostatic inversion for fixed numerator K:
% hi_ref=K/(rho_w-rho_obs), hi_model=K/(rho_w-rho_pred).
% Hence hi_model-hi_ref=hi_ref*(rho_pred-rho_obs)/(rho_w-rho_pred).
% K is defined using measured thickness and observed core density, so this
% isolates density effects rather than mixing them with freeboard/snow errors.
% 25 cm is an illustrative sensitivity, not a recommended new threshold.
Impact = table();
for H=[H0 H_TEST]
    pp=estimate(fb,hs,H);
    e=pp-rho;
    assert(all(pp(q)<RHO_W),'Invalid density for hydrostatic inversion.');
    dh=hi.*e./(RHO_W-pp);
    for a=1:3
        if a==1, age=q; an="All ice";
        elseif a==2, age=q&thin; an="Thin ice";
        else, age=q&~thin; an="Thicker ice"; end
        for k=1:4
            if k==4, use=age; pn="All periods";
            else, use=age&period==k; pn=periodNames(k); end
            if ~any(use), continue; end
            row=table(string(source),100*H,an,pn,nnz(use),mean(hi(use)), ...
                mean(e(use)),sqrt(mean(e(use).^2)),100*mean(dh(use)), ...
                100*sqrt(mean(dh(use).^2)),100*mean(abs(dh(use))), ...
                'VariableNames',{'Source','SnowThreshold_cm','ThicknessGroup','Period','N', ...
                'MeanThickness_m','DensityBias','DensityRMSE','EquivalentHiBias_cm', ...
                'EquivalentHiRMSE_cm','EquivalentHiMAE_cm'});
            Impact=[Impact;row]; %#ok<AGROW>
        end
    end
end
fprintf('\n=== DENSITY-ONLY EQUIVALENT THICKNESS ERROR ===\n');
disp(Impact(Impact.Period=="All periods",:));
fprintf('Core-based fixed-numerator sensitivity, not actual satellite retrieval or volume error.\n');

%% All autumn observations: retain FYI and older ice
u=q & period==2;
Autumn=C(u,{'InputRow','Dataset','Core','Date','IceAge','Thickness_m', ...
    'Temperature_C','MeasuredSnow_m','Observed_kgm3','CellTimeGroup'});
Autumn.PredictorSnow_cm=100*hs(u);
Autumn.PredictorFreeboard_cm=100*fb(u);
Autumn.EstimatedDensity=pred(u);
Autumn.Covered=hs(u)>=H0;
Autumn=sortrows(Autumn,'Date');
fprintf('\n=== AUTUMN CORES (ALL AGES) ===\n'); disp(Autumn);

%% Fixed-branch threshold sensitivity: all ages, same paired observations
% A single threshold is applied throughout the year. Period-specific curves
% are diagnostics, NOT proposed calendar-dependent parameterizations.
threshold_cm = (1:0.1:30)';
rmse = nan(numel(threshold_cm),4);
rmseHi = nan(size(rmse));
for j=1:numel(threshold_cm)
    pp=estimate(fb,hs,threshold_cm(j)/100);
    e=pp-rho;
    dh=hi.*e./(RHO_W-pp);
    for k=1:4
        if k==4, u=q; else, u=q & period==k; end
        if any(u)
            rmse(j,k)=sqrt(mean(e(u).^2));
            rmseHi(j,k)=100*sqrt(mean(dh(u).^2));
        end
    end
end
ThresholdScan=table(threshold_cm,rmse(:,1),rmse(:,2),rmse(:,3),rmse(:,4), ...
    rmseHi(:,1),rmseHi(:,2),rmseHi(:,3),rmseHi(:,4), ...
    'VariableNames',{'Threshold_cm','DensityRMSE_JunSep','DensityRMSE_OctNov', ...
    'DensityRMSE_DecMay','DensityRMSE_All','EquivalentHiRMSE_JunSep_cm', ...
    'EquivalentHiRMSE_OctNov_cm','EquivalentHiRMSE_DecMay_cm','EquivalentHiRMSE_All_cm'});
[bestR,jR]=min(rmse(:,4)); [bestH,jH]=min(rmseHi(:,4));
[~,j9]=min(abs(threshold_cm-100*H0));
fprintf('\n=== FIXED-BRANCH THRESHOLD SCAN: %s ===\n',sourceLabel);
fprintf('Pooled density RMSE minimum %.3f kg m^-3 at %.1f cm; at 9 cm %.3f.\n', ...
    bestR,threshold_cm(jR),rmse(j9,4));
fprintf('Density-only thickness RMSE minimum %.3f cm at %.1f cm; at 9 cm %.3f.\n', ...
    bestH,threshold_cm(jH),rmseHi(j9,4));
fprintf('All autumn cores fully on covered branch: %d of %d.\n', ...
    nnz(q & period==2 & hs>=H0),nnz(q & period==2));
for h=[5 9 25]
    [~,j]=min(abs(threshold_cm-h)); disp(ThresholdScan(j,:));
end

% Publication response uses no figure from this diagnostic.
% Set to true only for optional exploratory plotting.
makeExtraPlot = false;
if makeExtraPlot
%% One figure: annual context, prescribed density range and trade-off
cols=[.84 .34 .13; .16 .40 .69; .43 .45 .47];
shade=[.95 .95 .95]; ref=[.70 .70 .70];
rangeFace=[.85 .89 .91]; rangeEdge=[.55 .62 .66];
fig=figure('Color','w','Position',[70 50 1140 790]);
positions=[.085 .615 .875 .310; .085 .155 .395 .335; .565 .155 .395 .335];
ax=gobjects(3,1);
for k=1:3
    ax(k)=axes(fig,'Units','normalized','Position',positions(k,:));
    hold(ax(k),'on');
end
% The envelope is the fixed model's marginal prediction range across
% observed effective freeboards, evaluated at each hypothetical snow depth.
% It is NOT a confidence interval or a jointly sampled predictor envelope.
snowMax=max(25,5*ceil((max(100*hs(q))+1)/5));
snowGrid=linspace(0,snowMax/100,451);
fbGrid=max(fb(q),0);
lo=865+125*min(fbGrid,.28); up=911-20*max(fbGrid-.20,0);
weight=min(snowGrid/H0,1);
rangeRho=lo+(up-lo).*weight;
rangeLo=min(rangeRho,[],1); rangeHi=max(rangeRho,[],1);
yAll=[rho(q);rangeLo(:);rangeHi(:)];
yLim=[5*floor((min(yAll)-3)/5),5*ceil((max(yAll)+3)/5)];
yTicks=ceil(yLim(1)/10)*10:10:yLim(2);

% (a) Annual context, including already-dense older ice in autumn.
patch(ax(1),[5 7 7 5],[yLim(1) yLim(1) yLim(2) yLim(2)],shade, ...
    'EdgeColor','none','HandleVisibility','off');
yline(ax(1),890,'--','Color',ref,'LineWidth',.8,'HandleVisibility','off');
draw_obs(ax(1),x,rho,q,fyi,period,cols);
xlim(ax(1),[1 13]); xticks(ax(1),1.5:12.5); xticklabels(ax(1),months);
xlabel(ax(1),'Sampling month'); ylabel(ax(1),'Ice density (kg m^{-3})');

% (b) Same observations in snow space: show the model structure rather
% than selecting thin FYI alone. All ice ages matter for the compromise.
hRange=patch(ax(2),100*[snowGrid fliplr(snowGrid)], ...
    [rangeLo fliplr(rangeHi)],rangeFace,'EdgeColor','none');
plot(ax(2),100*snowGrid,rangeLo,'Color',rangeEdge,'LineWidth',.8,'HandleVisibility','off');
plot(ax(2),100*snowGrid,rangeHi,'Color',rangeEdge,'LineWidth',.8,'HandleVisibility','off');
xline(ax(2),100*H0,':','Color',[.35 .35 .35],'LineWidth',1,'HandleVisibility','off');
yline(ax(2),890,'--','Color',ref,'LineWidth',.8,'HandleVisibility','off');
draw_obs(ax(2),100*hs,rho,q,fyi,period,cols);
xlim(ax(2),[-.5 snowMax]); xticks(ax(2),0:10:snowMax);
xlabel(ax(2),snowLabel); ylabel(ax(2),'Ice density (kg m^{-3})');

% (c) Show WHY the 9-cm transition is retained. The black curve is
% pooled core RMSE; other curves show different seasonal trade-offs.
for k=1:3
    plot(ax(3),threshold_cm,rmse(:,k),'Color',cols(k,:),'LineWidth',1.6,'HandleVisibility','off');
end
plot(ax(3),threshold_cm,rmse(:,4),'k-','LineWidth',2.2,'HandleVisibility','off');
xline(ax(3),100*H0,':','Color',[.35 .35 .35],'LineWidth',1,'HandleVisibility','off');
xlim(ax(3),[3 30]); xticks(ax(3),[5 9 15 20 25 30]);
visible=threshold_cm>=3;
yr=rmse(visible,:); yr=yr(isfinite(yr));
ylim(ax(3),[max(0,floor(min(yr))-0.5) 5*ceil((max(yr)+.5)/5)]);
xlabel(ax(3),'Snow transition threshold (cm)'); ylabel(ax(3),'Density RMSE (kg m^{-3})');

titles={sprintf('Annual density evolution (%d cores)',nnz(q)), ...
    'Snow-dependent density range','Year-round threshold trade-off'};
for k=1:3
    set(ax(k),'FontName','Arial','FontSize',11,'LineWidth',.85, ...
        'TickDir','out','TickLength',[.009 .009],'Box','on','Layer','top');
    if k<=2, ylim(ax(k),yLim); yticks(ax(k),yTicks); end
    text(ax(k),0,1.035,sprintf('(%c)',96+k),'Units','normalized', ...
        'FontWeight','bold','FontSize',13,'HorizontalAlignment','left', ...
        'VerticalAlignment','bottom','Clipping','off');
    text(ax(k),.5,1.035,titles{k},'Units','normalized', ...
        'HorizontalAlignment','center','VerticalAlignment','bottom', ...
        'FontSize',11,'Clipping','off');
end
linkaxes(ax(1:2),'y');

% One shared legend. Line plus circle represents the same period in all
% three panels. Open markers identify older ice in panels (a,b).
h=gobjects(6,1);
for k=1:3
    h(k)=plot(ax(1),nan,nan,'-o','Color',cols(k,:),'MarkerFaceColor',cols(k,:), ...
        'MarkerSize',5,'LineWidth',1.3);
end
h(4)=plot(ax(1),nan,nan,'o','Color',[.35 .35 .35], ...
    'MarkerFaceColor','none','MarkerSize',6,'LineStyle','none','LineWidth',1.1);
h(5)=patch(ax(1),nan(1,4),nan(1,4),rangeFace,'EdgeColor',rangeEdge);
h(6)=plot(ax(1),nan,nan,'k-','LineWidth',2.2);
lg=legend(ax(1),h,{'Jun-Sep','Oct-Nov','Dec-May','Open: older ice', ...
    'Model range (b)','All cores (c)'},'Orientation','horizontal', ...
    'NumColumns',3,'Location','southoutside','Box','off','FontSize',10,'AutoUpdate','off');
lg.Units='normalized'; lg.Position=[.22 .020 .59 .075];
for k=1:3, ax(k).Position=positions(k,:); end
drawnow;
end

%% Export only this diagnostic's new outputs
outDir=fullfile(resDir,'R26_transition_tradeoff');
if ~isfolder(outDir), mkdir(outDir); end
writetable(Season,fullfile(outDir,['R26_seasonal_' source '.csv']));
writetable(Impact,fullfile(outDir,['R26_density_only_thickness_' source '.csv']));
writetable(Autumn,fullfile(outDir,['R26_autumn_' source '.csv']));
writetable(ThresholdScan,fullfile(outDir,['R26_threshold_scan_' source '.csv']));
if makeExtraPlot && SAVE_FIG
    if ~isfolder(figDir), mkdir(figDir); end
    outFile=fullfile(figDir,['R26_transition_tradeoff_' source '.png']);
    exportgraphics(fig,outFile,'Resolution',300);
    fprintf('\nSaved: %s\n',outFile);
end
fprintf('R26 completed. No production model or previous R25/R26 figures modified.\n');
end

function A=read_results(file)
opts=detectImportOptions(file,'TextType','string');
opts=setvartype(opts,{'Dataset','CampaignGroup','Core','Date','IceAge'},'string');
A=readtable(file,opts);
A.Date=datetime(A.Date,'InputFormat','dd-MMM-yyyy HH:mm:ss','Locale','en_US');
end

function rho=estimate(hf,hs,H)
% Fixed rounded R07/R14 model; H=9 cm for the baseline.
rho=nan(size(hf)); ok=isfinite(hf)&isfinite(hs)&hs>=0;
x=max(hf(ok),0); w=min(hs(ok)/H,1);
L=865+125*min(x,.28); U=911-20*max(x-.20,0);
rho(ok)=L+(U-L).*w;
end

function draw_obs(ax,x,y,q,fyi,period,cols)
% Open markers: older ice; filled: FYI. Plot autumn last.
for p=[3 1 2]
    u=q & period==p & ~fyi;
    if any(u)
        scatter(ax,x(u),y(u),38,'o','MarkerFaceColor','none', ...
            'MarkerEdgeColor',cols(p,:),'LineWidth',1.1,'HandleVisibility','off');
    end
    u=q & period==p & fyi;
    if any(u)
        scatter(ax,x(u),y(u),42,'o','MarkerFaceColor',cols(p,:), ...
            'MarkerEdgeColor',cols(p,:),'LineWidth',.6,'HandleVisibility','off');
    end
end
end
