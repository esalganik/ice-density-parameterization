function R27_CS2_low_snow_low_freeboard_fraction(monthsToAnalyze,snowCuts_m,fbCuts_m,yearRange)
% R27: winter low-snow/low-freeboard occurrence and thickness sensitivity.
% Save in revision/; run R27_CS2_low_snow_low_freeboard_fraction.
% Optional arguments: (2,[.05 .09 .15],[.10 .15 .20 .28],2011:2023).
% Panel (a): native CS2 valid ice area-time and volume-time fractions.
% Panels (b,c): signed density and equivalent thickness residuals versus
% measured ice thickness, using ALL valid December-May core matchups.
% Low product snow (<9 cm) highlighted: baseline 9-cm threshold and 5-cm
% sensitivity (same cores, fixed branches). Higher-snow predictions are
% identical at both thresholds. No refitting or seasonal threshold change.
% Core accuracy for the earlier local/satellite subsets remains in tables.
% Winter-only improvements do not establish better annual performance;
% export paired 5/9-cm statistics for winter, annual and seasonal cohorts.
% Volume uses native CS2 product thickness, not independent thickness.
% Core equivalent thickness errors isolate density at fixed hydrostatic
% numerator; they are not actual retrieved thickness errors.
% Native area/volume fractions are not fractions of all Arctic sea ice.

if nargin<1 || isempty(monthsToAnalyze), monthsToAnalyze=2; end
if nargin<2 || isempty(snowCuts_m), snowCuts_m=[.05 .09 .15]; end
if nargin<3 || isempty(fbCuts_m), fbCuts_m=[.10 .15 .20 .28]; end
if nargin<4 || isempty(yearRange), yearRange=2011:2023; end
validateattributes(monthsToAnalyze,{'numeric'},{'vector','integer','>=',1,'<=',12});
validateattributes(snowCuts_m,{'numeric'},{'vector','positive','finite'});
validateattributes(fbCuts_m,{'numeric'},{'vector','positive','finite'});
validateattributes(yearRange,{'numeric'},{'vector','integer','positive'});
monthsToAnalyze=unique(monthsToAnalyze(:)'); yearRange=unique(yearRange(:)');
H0=.09; F0=.10; HI=.80; HS=.05; RW=1024; sicMin=15;
% Always retain the manuscript threshold and the primary satellite regime.
snowCuts_m=unique([snowCuts_m(:)' H0]); fbCuts_m=unique([fbCuts_m(:)' F0]);

%% 1. Locate repository and inputs (independent of current folder)
root=fileparts(mfilename('fullpath')); repoRoot=root;
while ~isfile(fullfile(repoRoot,'repo_paths.m'))
    parent=fileparts(repoRoot);
    assert(~strcmp(parent,repoRoot),'Repository root containing repo_paths.m not found.');
    repoRoot=parent;
end
addpath(repoRoot);
paths=repo_paths(repoRoot); cs2Dir=paths.cs2Biweekly;
revisionDir=fullfile(repoRoot,'revision'); res=fullfile(revisionDir,'results');
out=fullfile(res,'R27_low_snow_low_freeboard'); figDir=fullfile(revisionDir,'figures');
fCore=fullfile(repoRoot,'data','final','snow_model_matchups_with_models.mat');
fR07=fullfile(res,'R07_core_matchups.csv');
assert(isfolder(cs2Dir),'Missing CS2 directory: %s',cs2Dir);
assert(isfile(fR07),'Missing %s. Run R07 first.',fR07);
assert(isfile(fCore),'Missing %s.',fCore);
for p={out,figDir}, if ~isfolder(p{1}), mkdir(p{1}); end, end

%% 2. Read and verify core matchups before scanning satellite files
opts=detectImportOptions(fR07,'TextType','string');
opts=setvartype(opts,{'Dataset','Core','Date','IceAge'},'string');
Q=readtable(fR07,opts);
Q.Date=datetime(Q.Date,'InputFormat','dd-MMM-yyyy HH:mm:ss','Locale','en_US');
S=load(fCore,'D'); D=S.D; ix=Q.InputRow;
assert(all(isfinite(ix)&ix==fix(ix)&ix>=1&ix<=height(D)) && ...
    numel(unique(ix))==height(Q),'Invalid or duplicate R07 core row IDs.');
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
rho=Q.Observed_kgm3; pred=Q.Satellite9; hi=Q.Thickness_m;
valid=Q.Valid==1 & isfinite(rho)&isfinite(pred)&pred<RW & ...
    isfinite(hi)&hi>0 & isfinite(Q.MeasuredSnow_m)&Q.MeasuredSnow_m>=0 & ...
    isfinite(Q.SatSnow_m)&Q.SatSnow_m>=0 & isfinite(Q.SatFB_m) & ...
    ~isnat(Q.Date);
% Confirm the same fixed rounded 9-cm density equation as R26 and R07.
f=max(Q.SatFB_m(valid),0); w=min(Q.SatSnow_m(valid)/H0,1);
lo=865+125*min(f,.28); up=911-20*max(f-.20,0);
assert(all(abs(pred(valid)-(lo+(up-lo).*w))<1e-7), ...
    'R07 Satellite9 differs from the fixed model. Inspect R07 before proceeding.');
winter=valid & ismember(month(Q.Date),[12 1 2 3 4 5]);
fyi=Q.IceAge=="FYI";
local=winter & fyi & hi<=HI & Q.MeasuredSnow_m<HS;
sat=winter & Q.SatSnow_m<H0 & Q.SatFB_m<F0;
err=pred-rho; dh=100*hi.*err./(RW-pred); % cm, density-only
% Same exact fixed branches, only the upper snow threshold changes.
pred5=nan(height(Q),1);
w5=min(Q.SatSnow_m(valid)/HS,1);
pred5(valid)=lo+(up-lo).*w5;
assert(all(pred5(valid)<RW),'Invalid alternative density for hydrostatic inversion.');
err5=pred5-rho; dh5=100*hi.*err5./(RW-pred5);
low=winter & Q.SatSnow_m<H0;
high=winter & Q.SatSnow_m>=H0;
assert(all(abs(pred5(high)-pred(high))<1e-7),'High-snow predictions changed unexpectedly.');

assert(any(winter),'No December-May R07 matchups.');
Group=["All Dec-May";"Measured thin ice";"Local thin low-snow FYI"; ...
    "Satellite low snow";"Satellite low snow and low freeboard"; ...
    "Both local and satellite definitions";"Satellite regime, February"; ...
    "Local regime, February";"Satellite regime, local snow >=5 cm"];
Mask={winter;winter&hi<=HI;local;winter&Q.SatSnow_m<H0;sat;local&sat; ...
    sat&month(Q.Date)==2;local&month(Q.Date)==2;sat&Q.MeasuredSnow_m>=HS};
CoreStats=table();
for j=1:numel(Group)
    u=Mask{j}; n=nnz(u);
    row=table(Group(j),n,numel(unique(Q.CellTimeGroup(u))),mean(hi(u)), ...
        mean(rho(u)),mean(pred(u)),mean(err(u)),sqrt(mean(err(u).^2)), ...
        sqrt(mean(dh(u).^2)),mean(abs(dh(u))), ...
        'VariableNames',{'Group','N','NCellTimeGroups','MeanThickness_m', ...
        'ObservedMean_kgm3','PredictedMean_kgm3','Bias_kgm3','RMSE_kgm3', ...
        'EquivalentHiRMSE_cm','EquivalentHiMAE_cm'});
    CoreStats=[CoreStats;row]; %#ok<AGROW>
end
CoreDetails=Q(winter,{'InputRow','Dataset','Core','Date','IceAge','Thickness_m', ...
    'Temperature_C','MeasuredSnow_m','Observed_kgm3','SatSnow_m','SatFB_m', ...
    'Satellite9','CellTimeGroup'});
CoreDetails.LocalRegime=local(winter); CoreDetails.SatelliteRegime=sat(winter);
CoreDetails.DensityError_kgm3=err(winter); CoreDetails.EquivalentHiError_cm=dh(winter);
CoreDetails.SatelliteLowSnow=low(winter);
CoreDetails.Satellite5=pred5(winter);
CoreDetails.DensityError5_kgm3=err5(winter);
CoreDetails.EquivalentHiError5_cm=dh5(winter);

% Paired comparison, always the same observations for the two thresholds.
% Include annual results so the winter-only improvement is not overinterpreted.
comparisonGroups=["All periods";"Jun-Sep";"Oct-Nov";"Dec-May"; ...
    "Dec-May thin";"Dec-May thicker";"Dec-May low product snow"; ...
    "Dec-May low product snow, thin";"Dec-May low product snow, thicker"; ...
    "Dec-May low snow and low freeboard";"Dec-May local thin low-snow FYI"];
comparisonMasks={valid;valid&ismember(month(Q.Date),6:9); ...
    valid&ismember(month(Q.Date),[10 11]);winter;winter&hi<=HI; ...
    winter&hi>HI;low;low&hi<=HI;low&hi>HI;sat;local};
ThresholdStats=table();
for j=1:numel(comparisonGroups)
    u=comparisonMasks{j};
    for threshold=[9 5]
        if threshold==9, pp=pred; ee=err; dd=dh;
        else, pp=pred5; ee=err5; dd=dh5; end
        row=table(comparisonGroups(j),threshold,nnz(u), ...
            numel(unique(Q.CellTimeGroup(u))),mean(hi(u)),mean(rho(u)), ...
            mean(pp(u)),mean(ee(u)),sqrt(mean(ee(u).^2)), ...
            mean(dd(u)),sqrt(mean(dd(u).^2)),mean(abs(dd(u))), ...
            'VariableNames',{'Group','SnowThreshold_cm','N','NCellTimeGroups', ...
            'MeanThickness_m','ObservedMean_kgm3','PredictedMean_kgm3', ...
            'DensityBias_kgm3','DensityRMSE_kgm3','EquivalentHiBias_cm', ...
            'EquivalentHiRMSE_cm','EquivalentHiMAE_cm'});
        ThresholdStats=[ThresholdStats;row]; %#ok<AGROW>
    end
end
fprintf('\n=== PAIRED 9 AND 5 CM THRESHOLD SENSITIVITY ===\n');
disp(ThresholdStats);
fprintf('Core-based fixed-numerator sensitivity; not actual retrieval error.\n');

fprintf('\n=== DECEMBER-MAY CORE MATCHUPS (all available campaign years) ===\n');
disp(CoreStats);
fprintf('Local regime: %d cores; satellite regime: %d; overlap: %d.\n',nnz(local),nnz(sat),nnz(local&sat));
fprintf('Satellite-regime cores with local snow >=5 cm: %d of %d.\n',nnz(sat&Q.MeasuredSnow_m>=HS),nnz(sat));
fprintf('Both February local cores and all other selected cores are retained.\n');
disp(CoreDetails(CoreDetails.LocalRegime|CoreDetails.SatelliteRegime,:));
if nnz(valid)~=85 || nnz(winter)~=51 || nnz(local)~=4 || nnz(sat)~=11
    warning('R07 cohort differs from archived 85/51/4/11 counts; inspect results.');
end

%% 3. Discover native CS2 biweekly files, following R15 date convention
files=dir(fullfile(cs2Dir,'**','*_v2p0.nc')); fd=NaT(numel(files),1);
for k=1:numel(files)
    tok=regexp(files(k).name,'_(\d{8})_v2p0\.nc$','tokens','once');
    if ~isempty(tok), fd(k)=datetime(tok{1},'InputFormat','yyyyMMdd'); end
end
use=~isnat(fd)&ismember(year(fd),yearRange)&ismember(month(fd),monthsToAnalyze);
files=files(use); fd=fd(use); [fd,ix]=sort(fd); files=files(ix);
assert(~isempty(files),'No matching CS2 files in %s.',cs2Dir);
assert(numel(unique(fd))==numel(fd),'Duplicate CS2 file dates.');
for y=yearRange
    for m=monthsToAnalyze
        n=nnz(year(fd)==y & month(fd)==m);
        if n~=2, warning('%d-%02d: %d files instead of 2; inspect completeness.',y,m,n); end
    end
end
names={'Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec'};
monthLabel=strjoin(names(monthsToAnalyze),'-');
label=sprintf('%s_%d_%d',lower(strrep(monthLabel,'-','_')),min(yearRange),max(yearRange));
fprintf('\n=== CS2 DOMAIN OCCUPANCY: %s, %d files ===\n',monthLabel,numel(files));
fn=fullfile(files(1).folder,files(1).name);
lat=double(ncread(fn,'latitude')); lon=double(ncread(fn,'longitude'));
A=physical_area(lat,lon); geo=isfinite(A)&lat>=50&lat<=90;

%% 4. Accumulate exact weighted sums (same mask and area as original R27)
% Column order: count, area-time, volume-time, weighted hi, hs, hf.
% Store only additive summaries for each interval, not entire grids.
[ss,ff]=ndgrid(snowCuts_m,fbCuts_m);
cutS=[NaN;snowCuts_m(:);nan(numel(fbCuts_m),1);ss(:)];
cutF=[NaN;nan(numel(snowCuts_m),1);fbCuts_m(:);ff(:)];
nReg=numel(cutS); nFile=numel(files);
M=zeros(nReg,6,nFile); baseArea=zeros(nFile,1); dtDays=baseArea;
for k=1:nFile
    fn=fullfile(files(k).folder,files(k).name);
    assert(isequaln(double(ncread(fn,'latitude')),lat)&& ...
        isequaln(double(ncread(fn,'longitude')),lon),'Grid changes in %s.',fn);
    hf=readgrid(fn,'sea_ice_freeboard',size(lat));
    hs=readgrid(fn,'snow_depth',size(lat));
    sic=readgrid(fn,'sea_ice_concentration',size(lat));
    h=readgrid(fn,'sea_ice_thickness',size(lat));
    dt=double(ncread(fn,'time_interval'));
    assert(isscalar(dt)&&isfinite(dt)&&dt>0,'Invalid time_interval in %s.',fn);
    dtDays(k)=dt;
    base=geo&isfinite(sic)&sic>=sicMin&sic<=100;
    ok=base&isfinite(hf)&isfinite(hs)&hs>=0&isfinite(h)&h>0;
    wt=A.*sic/100*dt; baseArea(k)=sum(wt(base));
    hf=hf(ok); hs=hs(ok); h=h(ok); wt=wt(ok);
    for j=1:nReg
        u=true(size(h));
        if isfinite(cutS(j)), u=u&hs<cutS(j); end
        if isfinite(cutF(j)), u=u&hf<cutF(j); end
        v=wt(u); hh=h(u);
        M(j,:,k)=[nnz(u),sum(v),sum(v.*hh)/1000,sum(v.*hh), ...
            sum(v.*hs(u)),sum(v.*hf(u))];
    end
    if mod(k,10)==0||k==nFile, fprintf('Read %d/%d files.\n',k,nFile); end
end
P=sum(M,3); assert(P(1,2)>0&&P(1,3)>0,'No valid positive area/volume.');
All=make_table(P,cutS,cutF,label);
SnowOnly=All(isfinite(cutS)&isnan(cutF),:);
FBOnly=All(isnan(cutS)&isfinite(cutF),:);
Joint=sortrows(All(isfinite(cutS)&isfinite(cutF),:),{'SnowThreshold_cm','FreeboardThreshold_cm'});
Summary=table(string(label),string(monthLabel),nFile,nnz(squeeze(M(1,1,:))>0), ...
    P(1,1),P(1,2),P(1,3),100*P(1,2)/sum(baseArea), ...
    'VariableNames',{'GroupLabel','Months','NFilesSelected','NFilesWithValidCells', ...
    'NValidCellIntervals','ValidAreaTime_km2_days','ValidVolumeTime_km3_days','ValidAreaCoverage_pct'});
Yearly=table();
for y=unique(year(fd))'
    sel=year(fd)==y; PY=sum(M(:,:,sel),3);
    TY=make_table(PY,cutS,cutF,label);
    TY=TY(abs(cutS-H0)<1e-10&isfinite(cutF),:);
    TY.CalendarYear=repmat(y,height(TY),1);
    TY.NFiles=repmat(nnz(sel),height(TY),1);
    Yearly=[Yearly;TY]; %#ok<AGROW>
end
Files=table(string({files.name})',fd,dtDays,squeeze(M(1,1,:)),baseArea, ...
    squeeze(M(1,2,:)),squeeze(M(1,3,:)), ...
    'VariableNames',{'File','Date','IntervalDays','NValidCells','BaseAreaTime_km2_days', ...
    'ValidAreaTime_km2_days','ValidVolumeTime_km3_days'});
fprintf('\n=== VALID DOMAIN ===\n'); disp(Summary);
fprintf('\n=== SNOW ONLY ===\n'); disp(SnowOnly);
fprintf('\n=== FREEBOARD ONLY ===\n'); disp(FBOnly);
fprintf('\n=== JOINT SNOW AND FREEBOARD ===\n'); disp(Joint);
main=abs(Joint.SnowThreshold_cm-100*H0)<1e-8;
J=sortrows(Joint(main,:),'FreeboardThreshold_cm');
primary=J(abs(J.FreeboardThreshold_cm-100*F0)<1e-8,:);
fprintf('\nSnow <9 cm and FB <10 cm: area %.1f%%, volume %.1f%%, mean product hi %.2f m.\n', ...
    primary.AreaFraction_pct,primary.VolumeFraction_pct,primary.MeanThickness_m);
fprintf('Area and volume refer to valid retrieval area-time/volume-time; no observed density at these grid cells.\n');

% Publication response uses no figure from this diagnostic.
% Set to true only for optional exploratory plotting.
makeExtraPlot = false;
if makeExtraPlot
%% 5. One compact figure: domain occupancy and paired residuals
% Grey: product snow >=9 cm (both models identical).
% Orange filled: low product snow, baseline threshold = 9 cm.
% Blue open: same low-product-snow cores, sensitivity threshold = 5 cm.
% No individual annotations, connecting lines, or different core cohorts.
blue=[.18 .42 .68]; orange=[.84 .37 .14]; gray=[.65 .65 .65]; dark=[.35 .35 .35];
fig=figure('Color','w','Units','pixels','Position',[60 100 1440 465]);
pos=[.065 .24 .248 .60;.392 .24 .248 .60;.719 .24 .248 .60];
ax=gobjects(3,1);
for j=1:3
    ax(j)=axes(fig,'Units','normalized','Position',pos(j,:)); hold(ax(j),'on');
end
% (a) Same occurrence statistics as previous R27.
b=bar(ax(1),1:height(J),[J.AreaFraction_pct J.VolumeFraction_pct],.78,'grouped');
b(1).FaceColor=blue; b(2).FaceColor=gray;
for j=1:2, b(j).EdgeColor='none'; end
xticks(ax(1),1:height(J)); xticklabels(ax(1),compose('%g',J.FreeboardThreshold_cm));
xlim(ax(1),[.4 height(J)+.6]);
yMax=max([J.AreaFraction_pct;J.VolumeFraction_pct]);
ylim(ax(1),[0,max(10,min(100,10*ceil((yMax+3)/10)))]);
xlabel(ax(1),'Freeboard threshold (cm)'); ylabel(ax(1),'Fraction of valid ice (%)');
% (b,c) Same x limits and same winter-spring cohort for both quantities.
% Signed residuals are prediction minus observation. A thinner-ice cutoff
% is shown for orientation only, not used to select the plotted population.
xMax=max(1,.5*ceil((max(hi(winter))+.05)/.5));
Y={err,dh}; Y5={err5,dh5};
ylabels={'Density residual (kg m^{-3})','Equivalent thickness residual (cm)'};
for j=2:3
    yy=Y{j-1}; alt=Y5{j-1};
    yline(ax(j),0,'--','Color',dark,'LineWidth',.85,'HandleVisibility','off');
    xline(ax(j),HI,':','Color',[.68 .68 .68],'LineWidth',.8,'HandleVisibility','off');
    scatter(ax(j),hi(high),yy(high),28,'o','MarkerFaceColor',gray, ...
        'MarkerEdgeColor',gray,'LineWidth',.5,'HandleVisibility','off');
    scatter(ax(j),hi(low),yy(low),43,'o','MarkerFaceColor',orange, ...
        'MarkerEdgeColor',orange,'LineWidth',.5,'HandleVisibility','off');
    % Larger open symbols preserve visibility when both predictions agree.
    scatter(ax(j),hi(low),alt(low),65,'o','MarkerFaceColor','none', ...
        'MarkerEdgeColor',blue,'LineWidth',1.25,'HandleVisibility','off');
    vals=[yy(winter);alt(winter);0];
    if j==2, step=10; else, step=5; end
    yl=[step*floor((min(vals)-.05*step)/step),step*ceil((max(vals)+.05*step)/step)];
    ylim(ax(j),yl); yticks(ax(j),yl(1):step:yl(2));
    xlim(ax(j),[0 xMax]); xticks(ax(j),0:.5:xMax);
    xlabel(ax(j),'Measured ice thickness (m)'); ylabel(ax(j),ylabels{j-1});
end
head1={sprintf('%s %d-%d',monthLabel,min(year(fd)),max(year(fd))), ...
    'Density errors (Dec-May)','Density-only thickness errors (Dec-May)'};
head2={sprintf('Product snow < %g cm',100*H0), ...
    sprintf('N = %d; low product snow: %d',nnz(winter),nnz(low)), ...
    sprintf('N = %d; fixed hydrostatic numerator',nnz(winter))};
for j=1:3
    set(ax(j),'FontName','Arial','FontSize',11,'TickDir','out','Box','on', ...
        'LineWidth',.85,'Layer','top','TickLength',[.009 .009]);
    text(ax(j),0,1.035,sprintf('(%c)',96+j),'Units','normalized', ...
        'HorizontalAlignment','left','VerticalAlignment','bottom', ...
        'FontWeight','bold','FontSize',13,'Clipping','off');
    text(ax(j),.5,1.12,head1{j},'Units','normalized','FontSize',11, ...
        'HorizontalAlignment','center','VerticalAlignment','bottom','Clipping','off');
    text(ax(j),.5,1.035,head2{j},'Units','normalized','FontSize',10, ...
        'HorizontalAlignment','center','VerticalAlignment','bottom','Clipping','off');
end
lg=legend(ax(1),b,{'Ice area-time','Ice volume-time'},'Orientation','horizontal', ...
    'Location','southoutside','FontSize',10,'Box','off','AutoUpdate','off');
lg.Units='normalized'; lg.Position=[.075 .035 .23 .07];
% Shared legend for both residual panels; no annotations inside axes.
h=gobjects(3,1);
h(1)=plot(ax(2),NaN,NaN,'o','Color',gray,'MarkerFaceColor',gray,'MarkerSize',5,'LineStyle','none');
h(2)=plot(ax(2),NaN,NaN,'o','Color',orange,'MarkerFaceColor',orange,'MarkerSize',6,'LineStyle','none');
h(3)=plot(ax(2),NaN,NaN,'o','Color',blue,'MarkerFaceColor','none','MarkerSize',7,'LineWidth',1.25,'LineStyle','none');
lg2=legend(ax(2),h,{'Snow >=9 cm (both)','Snow <9 cm: 9-cm threshold','Same cores: 5-cm threshold'}, ...
    'Orientation','horizontal','Location','southoutside','FontSize',10,'Box','off','AutoUpdate','off');
lg2.Units='normalized'; lg2.Position=[.38 .035 .58 .07];
for j=1:3, ax(j).Position=pos(j,:); end
drawnow;
end

%% 6. Export updated R27 tables and a separately named figure
writetable(Summary,fullfile(out,['R27_summary_' label '.csv']));
writetable(SnowOnly,fullfile(out,['R27_snow_only_' label '.csv']));
writetable(FBOnly,fullfile(out,['R27_freeboard_only_' label '.csv']));
writetable(Joint,fullfile(out,['R27_joint_' label '.csv']));
writetable(Yearly,fullfile(out,['R27_yearly_primary_' label '.csv']));
writetable(Files,fullfile(out,['R27_files_' label '.csv']));
writetable(CoreStats,fullfile(out,'R27_core_accuracy_DecMay.csv'));
writetable(CoreDetails,fullfile(out,'R27_core_details_DecMay.csv'));
writetable(ThresholdStats,fullfile(out,'R27_paired_threshold_accuracy.csv'));
% No diagnostic figure exported; tabular results remain reproducible.
fprintf('\nTables: %s\n',out);
fprintf('R27 completed. No production model or R25/R26 figure changed.\n');
end

function T=make_table(P,s,f,label)
% NaN threshold means no restriction. Empty subsets have NaN means.
a=P(:,2); v=P(:,3); den=a; den(den==0)=NaN;
T=table(repmat(string(label),size(P,1),1),100*s,100*f,P(:,1),a, ...
    100*a/P(1,2),v,100*v/P(1,3),P(:,4)./den,100*P(:,5)./den, ...
    100*P(:,6)./den,'VariableNames',{'GroupLabel','SnowThreshold_cm', ...
    'FreeboardThreshold_cm','NCellIntervals','AreaTime_km2_days','AreaFraction_pct', ...
    'VolumeTime_km3_days','VolumeFraction_pct','MeanThickness_m','MeanSnow_cm','MeanFreeboard_cm'});
end
function x=readgrid(fn,var,sz)
x=double(ncread(fn,var)); assert(isequal(size(x),sz),'Unexpected grid for %s in %s.',var,fn);
end
function A=physical_area(lat,lon)
% Same WGS84 center-scale approximation as R15/R27 (80 km projected grid).
a=6378.137; e=sqrt(6.6943799901413165e-3); phi=deg2rad(min(lat,89.999999));
phic=deg2rad(70); tc=tan(pi/4-phic/2)/((1-e*sin(phic))/(1+e*sin(phic)))^(e/2);
mc=cos(phic)/sqrt(1-e^2*sin(phic)^2);
t=tan(pi/4-phi/2)./((1-e*sin(phi))./(1+e*sin(phi))).^(e/2);
m=cos(phi)./sqrt(1-e^2*sin(phi).^2); r=a*mc/tc.*t; k=r./(a*m); A=(80./k).^2;
A(~isfinite(lat)|~isfinite(lon)|lat<0|lat>90)=NaN;
end
