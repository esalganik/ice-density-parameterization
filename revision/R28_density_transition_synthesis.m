function R28_density_transition_synthesis
% R28: Year-round density parameterization and winter limitations.
% Save in revision/ and run R28_density_transition_synthesis.
% (a) Measured density versus satellite-product snow, all valid matchups.
% (b) Seasonal and pooled density RMSE for fixed-branch thresholds 1-30 cm.
% (c) Winter-spring density residuals at the prescribed 9 cm threshold.
% All observations are retained. The scan is descriptive, not independent
% validation or a refit. Thickness sensitivity is reported in tables only.
% Shading in (a) is a marginal model range over sampled freeboards, NOT a
% confidence interval. Black rings mark all locally thin, low-snow winter FYI.
% No new predictors, NetCDF rereading, or production model changes.

H0=0.09; HI=0.80; RW=1024;
revisionDir=fileparts(mfilename('fullpath'));
repoRoot=fileparts(revisionDir);
fCore=fullfile(repoRoot,'data','final','snow_model_matchups_with_models.mat');
fR07=fullfile(revisionDir,'results','R07_core_matchups.csv');
assert(isfile(fCore),'Missing %s. Save R28 inside repository revision/.',fCore);
assert(isfile(fR07),'Missing %s. Run R07 first.',fR07);
figDir=fullfile(revisionDir,'figures');
if ~isfolder(figDir), mkdir(figDir); end
resDir=fullfile(revisionDir,'results','R28_year_round');
if ~isfolder(resDir), mkdir(resDir); end

%% Read the existing matchups and verify the core identities
opts=detectImportOptions(fR07,'TextType','string');
opts=setvartype(opts,{'Dataset','Core','Date','IceAge'},'string');
Q=readtable(fR07,opts);
Q.Date=datetime(Q.Date,'InputFormat','dd-MMM-yyyy HH:mm:ss','Locale','en_US');
S=load(fCore,'D'); D=S.D; ix=Q.InputRow;
assert(all(isfinite(ix)&ix==fix(ix)&ix>=1&ix<=height(D)) && ...
    numel(unique(ix))==height(Q),'Invalid or duplicate R07 row IDs.');
dates=D.date; if ~isdatetime(dates), dates=datetime(dates); end
assert(all(strtrim(string(D.dataset(ix)))==strtrim(Q.Dataset)) && ...
    all(strtrim(string(D.core(ix)))==strtrim(Q.Core)) && ...
    all(dates(ix)==Q.Date) && ...
    all(abs(D.density_lab_kgm3(ix)-Q.Observed_kgm3)<1e-7) && ...
    all(abs(D.ice_thickness_m(ix)-Q.Thickness_m)<1e-8) && ...
    all(abs(D.hs(ix)-Q.MeasuredSnow_m)<1e-8) && ...
    all(abs(D.temperature_C(ix)-Q.Temperature_C)<1e-8), ...
    'R07 differs from current core table. Rebuild R07.');
clear S D dates

rho=Q.Observed_kgm3; hi=Q.Thickness_m; hs=Q.SatSnow_m;
hf=Q.SatFB_m; pred=Q.Satellite9;
valid=Q.Valid==1 & isfinite(rho)&rho<RW & ...
    isfinite(pred)&pred<RW & isfinite(hi)&hi>0 & ...
    isfinite(hs)&hs>=0 & isfinite(hf) & ...
    isfinite(Q.MeasuredSnow_m)&Q.MeasuredSnow_m>=0 & ~isnat(Q.Date);
assert(any(valid),'No valid R07 satellite matchups.');
% Verify that the plotted envelope uses the very same prescribed equation.
f=max(hf(valid),0);
L=865+125*min(f,.28); U=911-20*max(f-.20,0);
w=min(hs(valid)/H0,1);
assert(all(abs(pred(valid)-(L+(U-L).*w))<1e-7), ...
    'R07 Satellite9 differs from the fixed rounded formulation.');
m=month(Q.Date);
summer=valid&ismember(m,6:9); autumn=valid&ismember(m,[10 11]);
winter=valid&ismember(m,[12 1 2 3 4 5]);
assert(any(summer)&&any(autumn)&&any(winter),'All three periods are required.');
thin=hi<=HI;
low=winter&hs<H0; high=winter&hs>=H0;
local=winter&thin&Q.IceAge=="FYI"&Q.MeasuredSnow_m<.05;
e=pred-rho;
dh=nan(height(Q),1);
dh(valid)=100*hi(valid).*e(valid)./(RW-pred(valid)); % cm
if nnz(valid)~=85 || nnz(winter)~=51 || nnz(low)~=13
    warning('R07 counts differ from archived 85/51/13. Plot uses current data.');
end

%% Console summary for the caption and reviewer response
% These are equal-core-weighted descriptive matchup statistics.
labels=["All periods";"Dec-May";"Dec-May thin";"Dec-May thicker"; ...
    "Dec-May low product snow";"Dec-May low snow and low freeboard"; ...
    "Dec-May locally thin low-snow FYI";"Dec-May low product snow, thin"; ...
    "Dec-May low product snow, thicker";"Dec-May both local and satellite low snow/FB"];
masks={valid;winter;winter&thin;winter&~thin;low;low&hf<.10; ...
    local;low&thin;low&~thin;local&low&hf<.10};
Stats=table();
for j=1:numel(labels)
    u=masks{j};
    row=table(labels(j),nnz(u),numel(unique(Q.CellTimeGroup(u))), ...
        mean(hi(u)),mean(rho(u)),mean(pred(u)),mean(e(u)), ...
        sqrt(mean(e(u).^2)),mean(dh(u)),sqrt(mean(dh(u).^2)), ...
        'VariableNames',{'Group','N','NCellTimeGroups','MeanThickness_m', ...
        'ObservedDensity','PredictedDensity','DensityBias','DensityRMSE', ...
        'EquivalentHiBias_cm','EquivalentHiRMSE_cm'});
    Stats=[Stats;row]; %#ok<AGROW>
end
fprintf('\n=== R28: final 9-cm satellite formulation ===\n'); disp(Stats);
fprintf('Density-only thickness residual: hi*(rho_pred-rho_obs)/(1024-rho_pred).\n');
fprintf('Not total satellite retrieval error or independent coefficient validation.\n');
fprintf('Dec-May densities below 890: observed %d/%d; predicted %d/%d.\n', ...
    nnz(winter&rho<890),nnz(winter),nnz(winter&pred<890),nnz(winter));
fprintf('Local low-snow thin FYI: %d; also satellite low snow and FB: %d.\n', ...
    nnz(local),nnz(local&low&hf<.10));
% Reproduce the previously tested 5/9 cm fixed-branch trade-off on the
% identical satellite-matchup cohort. These are descriptive, not LOCO.
p5=nan(height(Q),1);
p5(valid)=L+(U-L).*min(hs(valid)/.05,1);
assert(all(p5(valid)<RW),'Invalid alternate density.');
e5=p5-rho; dh5=100*hi.*e5./(RW-p5);
periodLabels=["All periods";"Jun-Sep";"Oct-Nov";"Dec-May"];
periodMasks={valid;summer;autumn;winter};
Tradeoff=table();
for j=1:numel(periodLabels)
    u=periodMasks{j};
    for t=[5 9]
        if t==5, ee=e5; dd=dh5; else, ee=e; dd=dh; end
        row=table(periodLabels(j),t,nnz(u),mean(ee(u)),sqrt(mean(ee(u).^2)), ...
            mean(dd(u)),sqrt(mean(dd(u).^2)), ...
            'VariableNames',{'Period','SnowThreshold_cm','N','DensityBias_kgm3', ...
            'DensityRMSE_kgm3','EquivalentHiBias_cm','EquivalentHiRMSE_cm'});
        Tradeoff=[Tradeoff;row]; %#ok<AGROW>
    end
end
fprintf('\n=== Fixed-branch threshold comparison (same cores) ===\n'); disp(Tradeoff);

%% Full fixed-branch threshold scan, as in R26 (not a fit or CV)
% Each threshold is applied to ALL seasons, on the identical 85 matchups.
% Pooled RMSE weights each core equally, not each season, grid cell or year.
% The equal-period summary is only a weighting sensitivity (not a target
% for optimization). No seasonal thresholds are fitted or selected.
threshold_cm=(1:0.1:30)';
periods={summer,autumn,winter,valid};
rmse=nan(numel(threshold_cm),4); rmseHi=rmse;
for k=1:numel(threshold_cm)
    pp=nan(height(Q),1);
    pp(valid)=L+(U-L).*min(hs(valid)/(threshold_cm(k)/100),1);
    assert(all(pp(valid)<RW),'Invalid density in threshold scan.');
    ee=pp-rho; dd=100*hi.*ee./(RW-pp);
    for j=1:4
        u=periods{j};
        rmse(k,j)=sqrt(mean(ee(u).^2));
        rmseHi(k,j)=sqrt(mean(dd(u).^2));
    end
end
[i5,i9]=deal(find(abs(threshold_cm-5)<1e-8,1), ...
    find(abs(threshold_cm-9)<1e-8,1));
assert(max(abs(rmse(i9,:)-[sqrt(mean(e(summer).^2)), ...
    sqrt(mean(e(autumn).^2)),sqrt(mean(e(winter).^2)), ...
    sqrt(mean(e(valid).^2))]))<1e-8,'9 cm scan mismatch.');
assert(abs(rmse(i5,4)-sqrt(mean(e5(valid).^2)))<1e-8, ...
    '5 cm scan mismatch.');
[bestR,ir]=min(rmse(:,4)); [bestH,ih]=min(rmseHi(:,4));
equalPeriodR=sqrt(mean(rmse(:,1:3).^2,2));
equalPeriodH=sqrt(mean(rmseHi(:,1:3).^2,2));
Scan=table(threshold_cm,rmse(:,1),rmse(:,2),rmse(:,3),rmse(:,4), ...
    rmseHi(:,1),rmseHi(:,2),rmseHi(:,3),rmseHi(:,4), ...
    equalPeriodR,equalPeriodH,'VariableNames',{'Threshold_cm', ...
    'DensityRMSE_JunSep','DensityRMSE_OctNov','DensityRMSE_DecMay', ...
    'DensityRMSE_Pooled','ThicknessRMSE_JunSep_cm','ThicknessRMSE_OctNov_cm', ...
    'ThicknessRMSE_DecMay_cm','ThicknessRMSE_Pooled_cm', ...
    'DensityRMSE_EqualPeriod','ThicknessRMSE_EqualPeriod_cm'});
fprintf('\n=== Year-round trade-off: descriptive fixed-branch scan ===\n');
fprintf('Pooled density minimum %.3f kg m^-3 at %.1f cm; at 9 cm %.3f.\n', ...
    bestR,threshold_cm(ir),rmse(i9,4));
fprintf('Pooled equivalent thickness minimum %.3f cm at %.1f cm; at 9 cm %.3f.\n', ...
    bestH,threshold_cm(ih),rmseHi(i9,4));
fprintf('Equal-period density RMSE, 5 / 9 cm: %.3f / %.3f kg m^-3.\n', ...
    equalPeriodR(i5),equalPeriodR(i9));
fprintf('Equal-period equivalent thickness RMSE, 5 / 9 cm: %.3f / %.3f cm.\n', ...
    equalPeriodH(i5),equalPeriodH(i9));
fprintf('Equal-period metric weights the three seasonal groups equally.\n');
fprintf('Neither pooled nor equal-period metric represents pan-Arctic area-time.\n');
writetable(Scan,fullfile(resDir,'R28_threshold_scan.csv'));

Q.LocalThinLowSnowFYI=local; Q.WinterLowProductSnow=low;
Q.DensityResidual9_kgm3=e; Q.EquivalentThicknessResidual9_cm=dh;
Q.DensityResidual5_kgm3=e5; Q.EquivalentThicknessResidual5_cm=dh5;
fprintf('\n=== All locally thin, low-snow Dec-May FYI ===\n');
disp(Q(local,{'Dataset','Core','Date','Thickness_m','MeasuredSnow_m', ...
    'SatSnow_m','SatFB_m','Observed_kgm3','Satellite9', ...
    'DensityResidual9_kgm3','EquivalentThicknessResidual9_cm'}));
writetable(Stats,fullfile(resDir,'R28_summary.csv'));
writetable(Tradeoff,fullfile(resDir,'R28_threshold_comparison.csv'));
writetable(Q(valid,:),fullfile(resDir,'R28_matchups.csv'));


%% Panel (a): model range across the observed satellite freeboards
% Evaluate the model over the same effective freeboards for each snow depth.
% No sample-specific density observations enter this envelope calculation.
xSnowMax=max(20,10*ceil((max(100*hs(valid))+1)/10));
snowGrid=linspace(0,xSnowMax/100,501);
ww=min(snowGrid/H0,1);
rangeRho=L+(U-L).*ww; % implicit expansion: freeboards x snow depths
rlo=min(rangeRho,[],1); rhi=max(rangeRho,[],1);

%% Single clean figure, panel labels outside the axes
cols=[.83 .32 .12; .15 .38 .68; .45 .47 .49];
lowColor=[.12 .48 .46]; highColor=[.66 .67 .68];
rangeFace=[.86 .90 .93]; rangeEdge=[.56 .64 .68];
ref=[.60 .60 .60];
fig=figure('Color','w','Units','pixels','Position',[60 80 1500 590]);
pos=[.065 .25 .265 .60; .395 .25 .265 .60; .725 .25 .255 .60];
ax=gobjects(3,1);
for j=1:3
    ax(j)=axes(fig,'Units','normalized','Position',pos(j,:)); hold(ax(j),'on');
end
patch(ax(1),100*[snowGrid fliplr(snowGrid)],[rlo fliplr(rhi)], ...
    rangeFace,'EdgeColor','none','HandleVisibility','off');
plot(ax(1),100*snowGrid,rlo,'Color',rangeEdge,'LineWidth',.75,'HandleVisibility','off');
plot(ax(1),100*snowGrid,rhi,'Color',rangeEdge,'LineWidth',.75,'HandleVisibility','off');
xline(ax(1),100*H0,':','Color',ref,'LineWidth',.9,'HandleVisibility','off');
yline(ax(1),890,'--','Color',ref,'LineWidth',.85,'HandleVisibility','off');
periods={summer,autumn,winter};
% Draw winter first and autumn last. All 85 matchups remain visible.
for j=[3 1 2]
    u=periods{j}&~thin;
    scatter(ax(1),100*hs(u),rho(u),40,'o','MarkerFaceColor','none', ...
        'MarkerEdgeColor',cols(j,:),'LineWidth',1.05,'HandleVisibility','off');
    u=periods{j}&thin;
    scatter(ax(1),100*hs(u),rho(u),43,'o','MarkerFaceColor',cols(j,:), ...
        'MarkerEdgeColor',cols(j,:),'LineWidth',.55,'HandleVisibility','off');
end
scatter(ax(1),100*hs(local),rho(local),92,'o','MarkerFaceColor','none', ...
    'MarkerEdgeColor','k','LineWidth',1.0,'HandleVisibility','off');
xlim(ax(1),[-.5 xSnowMax]); xticks(ax(1),0:10:xSnowMax);
vals=[rho(valid);rlo(:);rhi(:)];
yl=[5*floor((min(vals)-3)/5),5*ceil((max(vals)+3)/5)];
ylim(ax(1),yl); yticks(ax(1),ceil(yl(1)/10)*10:10:yl(2));
xlabel(ax(1),'Satellite-product snow thickness (cm)'); ylabel(ax(1),'Measured ice density (kg m^{-3})');

%% Panel (b): the year-round trade-off (all seasons, same branches)
% Seasonal lines match panel (a). The black curve is the pooled objective.
% Reference lines distinguish the tested 5 cm and prescribed 9 cm values.
xline(ax(2),5,'--','Color',ref,'LineWidth',.85,'HandleVisibility','off');
xline(ax(2),9,':','Color',[.22 .22 .22],'LineWidth',1.25,'HandleVisibility','off');
for j=1:3
    plot(ax(2),threshold_cm,rmse(:,j),'Color',cols(j,:), ...
        'LineWidth',1.65,'HandleVisibility','off');
end
plot(ax(2),threshold_cm,rmse(:,4),'k-','LineWidth',2.2,'HandleVisibility','off');
plot(ax(2),5,rmse(i5,4),'ko','MarkerSize',5,'MarkerFaceColor','w', ...
    'LineWidth',1.1,'HandleVisibility','off');
plot(ax(2),9,rmse(i9,4),'ko','MarkerSize',5,'MarkerFaceColor','k', ...
    'LineWidth',1.1,'HandleVisibility','off');
xlim(ax(2),[1 30]); xticks(ax(2),[1 5 9 15 20 25 30]);
yTop=5*ceil((max(rmse(:))+.5)/5);
ylim(ax(2),[0 yTop]); yticks(ax(2),0:5:yTop);
xlabel(ax(2),'Snow transition threshold (cm)'); ylabel(ax(2),'Density RMSE (kg m^{-3})');

%% Panel (c): remaining winter-spring density errors at 9 cm
% The same four local cores are ringed in (a,c). Product and local snow
% categories deliberately remain distinct. All signed errors are shown.
yline(ax(3),0,'--','Color',ref,'LineWidth',.85,'HandleVisibility','off');
xline(ax(3),HI,':','Color',ref,'LineWidth',.85,'HandleVisibility','off');
scatter(ax(3),hi(high),e(high),32,'o','MarkerFaceColor',highColor, ...
    'MarkerEdgeColor',highColor,'LineWidth',.5,'HandleVisibility','off');
scatter(ax(3),hi(low),e(low),49,'o','MarkerFaceColor',lowColor, ...
    'MarkerEdgeColor',lowColor,'LineWidth',.6,'HandleVisibility','off');
scatter(ax(3),hi(local),e(local),92,'o','MarkerFaceColor','none', ...
    'MarkerEdgeColor','k','LineWidth',1.0,'HandleVisibility','off');
vals=[e(winter);0]; step=10;
yl=[step*floor((min(vals)-.05*step)/step),step*ceil((max(vals)+.05*step)/step)];
ylim(ax(3),yl); yticks(ax(3),yl(1):step:yl(2));
xMax=max(1,.5*ceil((max(hi(winter))+.05)/.5));
xlim(ax(3),[0 xMax]); xticks(ax(3),0:.5:xMax);
xlabel(ax(3),'Measured ice thickness (m)'); ylabel(ax(3),'Density residual (kg m^{-3})');

heads={'Density-snow relationship','Year-round threshold trade-off', ...
    'Winter-spring density residuals'};
subs={sprintf('All seasons and ice ages (N = %d)',nnz(valid)), ...
    sprintf('Pooled RMSE at 5 / 9 cm: %.1f / %.1f kg m^{-3}',rmse(i5,4),rmse(i9,4)), ...
    sprintf('Thin / thicker RMSE: %.1f / %.1f kg m^{-3}', ...
        sqrt(mean(e(winter&thin).^2)),sqrt(mean(e(winter&~thin).^2)))};
for j=1:3
    set(ax(j),'FontName','Arial','FontSize',11,'TickDir','out','Box','on', ...
        'LineWidth',.85,'Layer','top','TickLength',[.009 .009]);
    text(ax(j),0,1.035,sprintf('(%c)',96+j),'Units','normalized', ...
        'HorizontalAlignment','left','VerticalAlignment','bottom', ...
        'FontWeight','normal','FontSize',11,'Clipping','off');
    text(ax(j),.5,1.10,heads{j},'Units','normalized','FontSize',11, ...
        'HorizontalAlignment','center','VerticalAlignment','bottom','Clipping','off');
    text(ax(j),.5,1.035,subs{j},'Units','normalized','FontSize',10, ...
        'HorizontalAlignment','center','VerticalAlignment','bottom','Clipping','off');
end
%% Compact legends, outside the plotting areas
h=gobjects(4,1);
for j=1:3
    h(j)=plot(ax(1),NaN,NaN,'o','Color',cols(j,:),'MarkerFaceColor',cols(j,:), ...
        'MarkerSize',5,'LineStyle','none');
end
h(4)=patch(ax(1),nan(1,4),nan(1,4),rangeFace,'EdgeColor',rangeEdge);
lg=legend(ax(1),h,{'Jun-Sep','Oct-Nov','Dec-May','Model range'}, ...
    'NumColumns',2,'Orientation','horizontal','Location','southoutside', ...
    'Box','off','FontSize',10,'AutoUpdate','off');
lg.Units='normalized'; lg.Position=[.065 .085 .265 .075];
annotation(fig,'textbox',[.058 .032 .28 .04], ...
    'String','Filled: h_i \leq 0.8 m; open: h_i > 0.8 m', ...
    'Interpreter','tex','HorizontalAlignment','center','EdgeColor','none', ...
    'FontName','Arial','FontSize',10,'Margin',0);
hb=gobjects(4,1);
for j=1:3
    hb(j)=plot(ax(2),NaN,NaN,'Color',cols(j,:),'LineWidth',1.65);
end
hb(4)=plot(ax(2),NaN,NaN,'k-','LineWidth',2.2);
lgb=legend(ax(2),hb,{sprintf('Jun-Sep (%d)',nnz(summer)), ...
    sprintf('Oct-Nov (%d)',nnz(autumn)),sprintf('Dec-May (%d)',nnz(winter)), ...
    sprintf('Pooled (%d)',nnz(valid))},'NumColumns',2,'Orientation','horizontal', ...
    'Location','southoutside','Box','off','FontSize',10,'AutoUpdate','off');
lgb.Units='normalized'; lgb.Position=[.395 .085 .265 .075];
annotation(fig,'textbox',[.388 .032 .28 .04], ...
    'String','Dashed: 5 cm; dotted: prescribed 9 cm', ...
    'HorizontalAlignment','center','EdgeColor','none','FontName','Arial', ...
    'FontSize',10,'Margin',0);
hc=gobjects(3,1);
hc(1)=plot(ax(3),NaN,NaN,'o','Color',highColor,'MarkerFaceColor',highColor, ...
    'MarkerSize',5,'LineStyle','none');
hc(2)=plot(ax(3),NaN,NaN,'o','Color',lowColor,'MarkerFaceColor',lowColor, ...
    'MarkerSize',6,'LineStyle','none');
hc(3)=plot(ax(3),NaN,NaN,'o','Color','k','MarkerFaceColor','none', ...
    'MarkerSize',8,'LineStyle','none','LineWidth',1);
lgc=legend(ax(3),hc,{'Product snow \geq 9 cm','Product snow < 9 cm', ...
    'Locally thin, low-snow FYI'},'NumColumns',2,'Orientation','horizontal', ...
    'Location','southoutside','Box','off','FontSize',9,'AutoUpdate','off','Interpreter','tex');
lgc.Units='normalized'; lgc.Position=[.722 .075 .265 .085];
annotation(fig,'textbox',[.72 .025 .265 .04], ...
    'String',sprintf('N = %d; predicted minus observed',nnz(winter)), ...
    'HorizontalAlignment','center','EdgeColor','none','FontName','Arial', ...
    'FontSize',10,'Margin',0);
% Ring definition: FYI in Dec-May, local snow <5 cm and hi <=0.8 m.
% The 890 kg m^-3 horizontal line in (a) is a reference, not a model bound.
for j=1:3, ax(j).Position=pos(j,:); end
drawnow;

out=fullfile(figDir,'R28_density_transition_synthesis_year_round.png');
exportgraphics(fig,out,'Resolution',300);
fprintf('\nSaved: %s\n',out);
fprintf('Tables: %s\n',resDir);
fprintf('R28 complete. Production models, data and R25-R27 figures are unchanged.\n');
end
