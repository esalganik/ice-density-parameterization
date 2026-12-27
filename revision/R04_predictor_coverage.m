function R04_predictor_coverage
% R04_PREDICTOR_COVERAGE  GRL revision, Comment 1.2.
% Compare published CryoSat-2 V2.0 freeboard and MERRA-2 SM-LG snow depth
% with the joint predictor domain of the original pack-ice calibration.
% No inversion of density, no refitting, no changes to original files.
% A convex hull describes geometric support, not independent validation.
% Coverage is conditional on common valid non-interpolated V2.0 and S2026 retrievals.
% Density occurrence always uses the manuscript S2026 fields.
% Snow-effective coverage uses the rounded manuscript 9 cm threshold, with
% exact R02 transition bounds also reported as a sensitivity.
% Primary weighting = physical grid-cell area * SIC * interval duration.
% Output: PNG only, plus CSV and MAT diagnostics, all under revision/.
% Version 5: fixed plot layout and row-specific frequency legends.

revisionDir = fileparts(mfilename('fullpath'));
paths = repo_paths(fileparts(revisionDir));
cs2Dir = paths.cs2Biweekly;
calFile = fullfile(revisionDir,'data','R02_snow_model_validation.mat');
outResults = fullfile(revisionDir,'results');
outFigures = fullfile(revisionDir,'figures');
if ~isfolder(outResults), mkdir(outResults); end
if ~isfolder(outFigures), mkdir(outFigures); end
assert(isfolder(cs2Dir),'Missing CS2 directory: %s',cs2Dir)
assert(isfile(calFile),'Run R02 first: %s',calFile)
S = load(calFile,'P','folds','cfg');
P = S.P;
C = P(P.Model=="DiagnosticFreeboard" & P.SnowProduct=="MERRA2" & P.Eligible,:);
assert(~isempty(C),'No eligible MERRA-2 diagnostic-freeboard calibration records.')
assert(numel(unique(C.InputRow))==height(C),'Duplicate calibration records.')
cal = [C.DiagnosticFreeboard_m C.InputSnow_m];
assert(all(isfinite(cal),'all'),'Nonfinite calibration predictors.')
assert(all(cal(:,2)>=0),'Negative snow depth in calibration.')
months = [2 7]; names = ["February" "July"];
snowCrit=.09; warmCrit=-2.5; % Published manuscript temperature breakpoint; descriptive only
fprintf('R04 version 5: fixed plot layout; unchanged coverage calculations.\n');
threshold = 890; sicMin = 15; years = 2011:2023;
Kall = hull_indices(cal);
fprintf('Calibration: %d pack-ice cores (all dates).\n',height(C));
fprintf('Full calibration ranges: freeboard %.4f to %.4f m; snow %.4f to %.4f m.\n',min(cal(:,1)),max(cal(:,1)),min(cal(:,2)),max(cal(:,2)))
% Use exact R02 coefficients to check consistency with published density.
% This is an implementation check, not an independent density validation.
F = S.folds(S.folds.Model=="DiagnosticFreeboard" & S.folds.SnowProduct=="MERRA2" & S.folds.Evaluation=="Fit" & S.folds.Status=="OK",:);
assert(height(F)==1,'Expected one successful full MERRA-2 freeboard fit.')
p = [F.P1 F.P2 F.SnowLow_m F.SnowHigh_m F.P5];

files = dir(fullfile(cs2Dir,'**','*.nc'));
D = NaT(numel(files),1);
for k=1:numel(files)
    t = regexp(files(k).name,'_(\d{8})_v2p0\.nc$','tokens','once');
    if ~isempty(t), D(k)=datetime(t{1},'InputFormat','yyyyMMdd'); end
end
q = ~isnat(D) & ismember(year(D),years) & ismember(month(D),months);
files=files(q); D=D(q); [D,ix]=sort(D); files=files(ix);
assert(~isempty(files),'No February/July 2011--2023 V2.0 files found.')
assert(all(ismember(months,month(D))),'At least one requested month is entirely absent.')
assert(numel(unique(D))==numel(D),'Duplicate biweekly dates; check the input directory.')
for m=1:2
    for y=years
        n=nnz(year(D)==y & month(D)==months(m));
        if n~=2, warning('%s %d: %d biweekly files rather than 2.',names(m),y,n); end
    end
end
fprintf('Selected %d files (expected 52 if complete).\n',numel(files));
first=fullfile(files(1).folder,files(1).name);
lat=double(ncread(first,'latitude')); lon=double(ncread(first,'longitude'));
assert(isequal(size(lat),size(lon)),'Coordinate sizes differ.')
[xx,yy,cellArea] = polar_geometry(lat,lon); % km, km, km^2
sz=[size(lat),numel(files)];
HF=nan(sz); HS=HF; RHO=HF; SIC=HF; HI=HF; TYPE=HF; DT=nan(numel(files),1);
fileNames=strings(numel(files),1);
for k=1:numel(files)
    fn=fullfile(files(k).folder,files(k).name); fileNames(k)=string(files(k).name);
    % Confirm source and grid match across the selected files.
    source=string(ncreadatt(fn,'/','ice_density_source'));
    assert(source=="Salganik_2026",'Unexpected density source in %s: %s',fn,source)
    assert(isequaln(double(ncread(fn,'latitude')),lat) && isequaln(double(ncread(fn,'longitude')),lon),'Grid changes in %s',fn)
    HF(:,:,k)=readgrid(fn,'sea_ice_freeboard',size(lat));
    HS(:,:,k)=readgrid(fn,'snow_depth',size(lat));
    RHO(:,:,k)=readgrid(fn,'sea_ice_density',size(lat));
    SIC(:,:,k)=readgrid(fn,'sea_ice_concentration',size(lat));
    HI(:,:,k)=readgrid(fn,'sea_ice_thickness',size(lat));
    TYPE(:,:,k)=readgrid(fn,'sea_ice_type',size(lat));
    DT(k)=double(ncread(fn,'time_interval'));
    assert(isfinite(DT(k)) && DT(k)>0,'Invalid time interval in %s',fn)
    if mod(k,10)==0 || k==numel(files), fprintf('Read %d/%d files.\n',k,numel(files)); end
end
% Match manuscript fields by coordinates and dates, not array index alone.
RHOms=nan(sz); HIms=RHOms; SICms=RHOms;
for m=1:2
    tags={'feb','jul'};
    fn=fullfile(paths.cs2Monthly,sprintf('uit_sit_v2northpolarstereo_80km_%s_2011-2023_v3p0.nc',tags{m}));
    assert(isfile(fn),'Missing manuscript file: %s',fn);
    la=double(ncread(fn,'latitude')); ln=double(ncread(fn,'longitude'));
    z=double(ncread(fn,'si_dens_S2026')); h=double(ncread(fn,'sit_S2026')); c=double(ncread(fn,'sic'));
    dd=datetime(double(ncread(fn,'time')),'ConvertFrom','datenum');
    if samegrid(la,ln,lat,lon)
        orientation="native";
    elseif samegrid(la',ln',lat,lon)
        z=permute(z,[2 1 3]); h=permute(h,[2 1 3]); c=permute(c,[2 1 3]); orientation="transpose";
    else
        error('Could not align manuscript grid: %s',fn);
    end
    assert(size(z,3)==numel(dd) && isequal(size(z),size(h),size(c)),'Manuscript dimensions differ.');
    fprintf('%s manuscript orientation: %s\n',names(m),orientation);
    for k=reshape(find(month(D)==months(m)),1,[])
        j=find(dateshift(dd,'start','day')==dateshift(D(k),'start','day'));
        assert(numel(j)==1,'No unique manuscript date match: %s',string(D(k)));
        RHOms(:,:,k)=z(:,:,j); HIms(:,:,k)=h(:,:,j); SICms(:,:,k)=c(:,:,j);
    end
end
badSIC=isfinite(SIC) & (SIC<0 | SIC>100);
if any(badSIC(:)), warning('Masking %d SIC values outside 0--100 percent.',nnz(badSIC)); SIC(badSIC)=NaN; end
% Use the observed (not locally interpolated) thickness product as a mask.
% Do not discard negative freeboards: count explicitly and repeat the
% coverage assessment with clipping to zero, matching the R02 calibration.
geo=isfinite(cellArea) & lat>=50 & lat<=90;
base = isfinite(SIC) & SIC>=sicMin & geo;
validV2 = base & isfinite(HF) & isfinite(HS) & HS>=0 & isfinite(RHO) & isfinite(HI) & HI>0;
valid = validV2 & isfinite(RHOms) & isfinite(HIms) & HIms>0 & isfinite(SICms) & SICms>=sicMin & SICms<=100;
Wv2=cellArea.*(SIC./100).*reshape(DT,1,1,[]); Wv2(~validV2)=0;
W=cellArea.*(SIC./100).*reshape(DT,1,1,[]); W(~valid)=0;
Wbase=cellArea.*(SIC./100).*reshape(DT,1,1,[]); Wbase(~base)=0;
assert(sum(W(:))>0,'No valid CS2 retrievals under the selected mask.')
for m=1:2, assert(any(valid(:,:,month(D)==months(m)),'all'),'No valid retrievals in %s.',names(m)); end
% Main classification uses the actual published predictor values.
% Sensitivity clips negative freeboards as in the original calibration.
insideAll=false(sz); insideClip=false(sz);
insideMarginal=false(sz); sparseInside=false(sz); nearest=nan(sz);
% A descriptive distance diagnostic: normalize each predictor by its full
% calibration range; use the 95th percentile of leave-one-core-out nearest
% neighbor distances as a reference. It is not a statistical confidence limit.
scale=max(cal,[],1)-min(cal,[],1); assert(all(scale>0),'Degenerate predictor range.')
refNN=inf(height(C),1);
for j=1:height(C)
    d=hypot((cal(:,1)-cal(j,1))/scale(1),(cal(:,2)-cal(j,2))/scale(2));
    d(j)=Inf; refNN(j)=min(d);
end
nn95=prctile(refNN,95);
for k=1:numel(files)
    q=valid(:,:,k); h=HF(:,:,k); s=HS(:,:,k);
    x=h(q); y=s(q);
    z=false(size(lat)); z(q)=inpolygon(x,y,cal(Kall,1),cal(Kall,2)); insideAll(:,:,k)=z;
    z=false(size(lat)); z(q)=inpolygon(max(x,0),y,cal(Kall,1),cal(Kall,2)); insideClip(:,:,k)=z;
    z=false(size(lat)); z(q)=x>=min(cal(:,1)) & x<=max(cal(:,1)) & y>=min(cal(:,2)) & y<=max(cal(:,2)); insideMarginal(:,:,k)=z;
    d=inf(size(x));
    for j=1:height(C)
        d=min(d,hypot((x-cal(j,1))/scale(1),(y-cal(j,2))/scale(2)));
    end
    z=nan(size(lat)); z(q)=d; nearest(:,:,k)=z;
    sparseInside(:,:,k)=insideAll(:,:,k) & z>nn95;
end
outsideAll=valid & ~insideAll; low=valid & RHOms<threshold;
negative=valid & HF<0; outsideClip=valid & ~insideClip;
% Check fixed candidate implementations on identical paired cells.
% No fitting to satellite densities. Exact R02 caps the high-freeboard branch
% at 908; the printed manuscript uses an uncapped linear decline.
args=S.cfg.hfArgs;
p5=[865 900 0 .05 .28]; p9=[865 900 0 .09 .28];
r5=calc(p5,HF,HS,args,false); r9=calc(p9,HF,HS,args,false);
rExact=calc(p,HF,HS,args,true);
labels=["V2 published: 5 cm";"Manuscript: 5 cm";"Manuscript: 9 cm";"Manuscript: exact R02";"Published minus manuscript"];
A=table();
for m=1:2
    q=valid & reshape(month(D)==months(m),1,1,[]);
    preds={r5,r5,r9,rExact,RHO}; targets={RHO,RHOms,RHOms,RHOms,RHOms};
    for j=1:numel(labels)
        e=preds{j}(q)-targets{j}(q); ww=W(q);
        A=[A; table(names(m),labels(j),nnz(q),sum(ww.*e)/sum(ww),sqrt(sum(ww.*e.^2)/sum(ww)),100*sum(ww(abs(e)<.1))/sum(ww), ...
            'VariableNames',{'Month','Comparison','N','Bias_kgm3','RMSE_kgm3','Within0p1_pct'})]; %#ok<AGROW>
    end
end
fprintf('\nImplementation checks on paired valid cells:\n'); disp(A);
writetable(A,fullfile(outResults,'R04_implementation_check.csv'));
if any(A.RMSE_kgm3(A.Comparison=="Manuscript: 9 cm")>1)
    warning('Rounded 9 cm equation does not closely reproduce S2026. Coverage is conditional on matched V2 predictors; confirm input consistency before reporting.');
end
% Fixed effective snow-space transformation: clip BOTH calibration and
% application snow to the lower/upper thresholds. Keep freeboard unchanged
% (including negative values); this is a geometric sensitivity, not proof
% of model validity. Report rounded 9 cm and exact R02 bounds separately.
insideEff=false(sz); insideEffExact=false(sz);
for k=1:numel(files)
    q=valid(:,:,k); x=HF(:,:,k); y=HS(:,:,k);
    for j=1:2
        if j==1, pp=p9; else, pp=p; end
        cEff=[cal(:,1),min(max(cal(:,2),pp(3)),pp(4))];
        yEff=min(max(y(q),pp(3)),pp(4));
        z=false(size(lat)); z(q)=in_support(cEff,x(q),yEff);
        if j==1, insideEff(:,:,k)=z;
        else, insideEffExact(:,:,k)=z; end
    end
end
outsideEff=valid & ~insideEff;
outsideEffExact=valid & ~insideEffExact;
checkErr=r9-RHOms; checkErr(~valid)=NaN;

% Snow regimes are model states, not calendar seasons. Near-zero snow is
% defined descriptively as <=1 cm; the actual lower branch endpoint is zero.
regimeNames=["Near-zero snow (<=1 cm)";"Transition (>1 to <9 cm)";"Snow-covered (>=9 cm)"];
coreRegime=1+double(cal(:,2)>.01)+double(cal(:,2)>=snowCrit);
satRegime=1+double(HS>.01)+double(HS>=snowCrit);
C.SnowRegime=regimeNames(coreRegime);
C.ThermalRegime=repmat("Warm",height(C),1);
C.ThermalRegime(C.Temperature_C<warmCrit)="Cold";
C.ThermalRegime(~isfinite(C.Temperature_C))="Unknown";
CoreRegimes=table(); SatelliteRegimes=table();
for j=1:3
    q=coreRegime==j; t0=C.Temperature_C(q); rho0=C.Observed_kgm3(q);
    CoreRegimes=[CoreRegimes; table(regimeNames(j),nnz(q),nnz(q & C.ThermalRegime=="Cold"),nnz(q & C.ThermalRegime=="Warm"), ...
        mean(t0,'omitnan'),mean(rho0,'omitnan'),nnz(q & C.Observed_kgm3<threshold), ...
        'VariableNames',{'SnowRegime','NCores','NCold','NWarm','MeanTemperature_C','MeanDensity_kgm3','NLowDensity'})]; %#ok<AGROW>
    for m=1:2
        im=valid & reshape(month(D)==months(m),1,1,[]); z=im & satRegime==j;
        den=sum(W(im)); dz=sum(W(z));
        SatelliteRegimes=[SatelliteRegimes; table(names(m),regimeNames(j),nnz(z),100*dz/den, ...
            100*sum(W(z & outsideAll))/dz,100*sum(W(z & outsideEff))/dz,100*sum(W(z & low))/dz, ...
            'VariableNames',{'Month','SnowRegime','NCells','AreaTime_pct','OutsideRaw_pct','OutsideSnowCapped_pct','LowDensity_pct'})]; %#ok<AGROW>
    end
end
fprintf('\nCore observations by snow regime (cold: T < %.2f C):\n',warmCrit); disp(CoreRegimes)
fprintf('\nSatellite snow regimes (within-regime percentages except AreaTime):\n'); disp(SatelliteRegimes)
writetable(CoreRegimes,fullfile(outResults,'R04_core_snow_regimes.csv'));
writetable(SatelliteRegimes,fullfile(outResults,'R04_satellite_snow_regimes.csv'));

% Summaries for all biweeks, each year/month and the pooled months.
Summary=table(); Annual=table(); Biweekly=table();
for m=1:2
    im=find(month(D)==months(m));
    Summary=[Summary; summarize(names(m),NaN,NaT,im)]; %#ok<AGROW>
    for y=years
        iy=im(year(D(im))==y);
        if ~isempty(iy), Annual=[Annual; summarize(names(m),y,NaT,iy)]; end %#ok<AGROW>
    end
    for k=reshape(im,1,[])
        Biweekly=[Biweekly; summarize(names(m),year(D(k)),D(k),k)]; %#ok<AGROW>
    end
end
fprintf('\nPooled area-time-weighted percentages (valid retrievals only):\n');
disp(Summary)
fprintf('\nAnnual summaries:\n'); disp(Annual(:,{'Month','Year','NFiles','OutsideFull_pct','OutsideFullEffective_pct','LowDensity_pct','LowOutsideFull_pct'}))
fprintf('\nDensity consistency check (rounded 9 cm minus manuscript):\n');
disp(Summary(:,{'Month','DensityCheckBias_kgm3','DensityCheckRMSE_kgm3'}))
if any(Summary.DensityCheckRMSE_kgm3>1)
    warning('9 cm equation differs from manuscript density (RMSE > 1 kg/m3). Low-density occurrence uses stored S2026, not recomputed density.')
end
writetable(Summary,fullfile(outResults,'R04_monthly_summary.csv'));
writetable(Annual,fullfile(outResults,'R04_annual_summary.csv'));
writetable(Biweekly,fullfile(outResults,'R04_biweekly_summary.csv'));
writetable(C,fullfile(outResults,'R04_calibration_predictors.csv'));

% Map quantities: fraction of valid ice-area-time at each grid cell.
MapFull=nan([size(lat),2]); MapLow=MapFull; MapLowOutside=MapFull; MapEff=MapFull; 
for m=1:2
    im=month(D)==months(m); ww=W(:,:,im); den=sum(ww,3);
    MapFull(:,:,m)=mapfrac(ww,outsideAll(:,:,im),den);
    MapEff(:,:,m)=mapfrac(ww,outsideEff(:,:,im),den);
    MapLow(:,:,m)=mapfrac(ww,low(:,:,im),den);
    MapLowOutside(:,:,m)=mapfrac(ww,low(:,:,im)&outsideEff(:,:,im),den);
end
save(fullfile(revisionDir,'data','R04_predictor_coverage.mat'),'C','p','Kall','D','fileNames','lat','lon','xx','yy','cellArea','DT','HF','HS','RHO','RHOms','HIms','SICms','SIC','HI','TYPE','valid','W','insideAll','insideClip','insideMarginal','sparseInside','nearest','nn95','low','checkErr','MapFull','MapLow','MapLowOutside','MapEff','insideEff','insideEffExact','CoreRegimes','SatelliteRegimes','snowCrit','warmCrit','A','validV2','Wv2','Summary','Annual','Biweekly','threshold','sicMin','cs2Dir','-v7.3');

% Reviewer figure: identical axes and color scales for both months.
% Publication response uses no figure from this diagnostic.
% Set to true only for optional exploratory plotting.
makeExtraPlot = false;
if makeExtraPlot
f=figure('Color','w','Units','centimeters','Position',[2 2 27 29]);
% Explicit axes avoid tiledlayout/colorbar listener conflict.
positions=[.085 .735 .365 .225; .49 .735 .365 .225; .085 .365 .365 .305; .49 .365 .365 .305; .085 .035 .365 .285; .49 .035 .365 .285];
barPositions=[.885 .735 .016 .225; .885 .365 .016 .305; .885 .035 .016 .285];
predAxes=gobjects(2,1);
% Shared predictor axes. Include all valid values, no hidden outliers.
xmin=min([cal(:,1);HF(valid)]); xmax=max([cal(:,1);HF(valid)]);
ymax=max([cal(:,2);HS(valid)]);
xe=linspace(min(0,xmin),max(.01,xmax),71); ye=linspace(0,max(.01,ymax),71);
H=cell(1,2); maxH=0;
for m=1:2
    im=month(D)==months(m); h=HF(:,:,im); s=HS(:,:,im); ww=W(:,:,im); q=ww>0;
    ix=discretize(h(q),xe); iy=discretize(s(q),ye); v=ww(q); good=isfinite(ix)&isfinite(iy);
    z=accumarray([iy(good) ix(good)],v(good),[numel(ye)-1 numel(xe)-1],@sum,0);
    % Normalize to percentage of total area-time, so the two months are comparable.
    z=100*z/sum(v); z(z<=0)=NaN; H{m}=log10(z); maxH=max(maxH,max(H{m}(:),[],'omitnan'));
end
cl=[-4 max(0,maxH)];
for m=1:2
    ax=axes(f,'Position',positions(m,:)); predAxes(m)=ax; hold(ax,'on');
    z=H{m}; imagesc(ax,(xe(1:end-1)+xe(2:end))/2,(ye(1:end-1)+ye(2:end))/2,z,'AlphaData',isfinite(z));
    set(ax,'YDir','normal','Color','w'); colormap(ax,flipud(gray(256))); caxis(ax,cl);
    h1=plot(ax,cal(Kall,1),cal(Kall,2),'-','Color',[.12 .43 .70],'LineWidth',1.8);
    h2=yline(ax,snowCrit,'--','9 cm','Color',[.2 .2 .2],'LineWidth',1.2);
    xline(ax,.20,':','Color',[.45 .45 .45]); xline(ax,.28,':','Color',[.45 .45 .45]);
    % Temperature categories avoid a second colormap on the grey histogram.
    cold=C.ThermalRegime=="Cold"; warm=C.ThermalRegime=="Warm";
    h3=scatter(ax,cal(cold,1),cal(cold,2),26,[.10 .48 .85],'filled','MarkerEdgeColor','w');
    h4=scatter(ax,cal(warm,1),cal(warm,2),26,[.92 .35 .10],'filled','MarkerEdgeColor','w');
    unknown=~(cold|warm); scatter(ax,cal(unknown,1),cal(unknown,2),20,[.5 .5 .5],'filled');
    % Display zoom only: histogram normalization and coverage retain all cells.
    xlim(ax,[-.025 .50]); ylim(ax,[0 .60]);
    xlabel(ax,'Ice freeboard (m)');
    if m==1, ylabel(ax,'Snow thickness (m)'); else, ax.YTickLabel={}; end
    title(ax,char(names(m)),'FontWeight','normal','FontSize',12);
    text(ax,.015,.97,sprintf('(%c)','a'+m-1),'Units','normalized','VerticalAlignment','top','FontWeight','bold','FontSize',11);
    if m==1, legend(ax,[h1 h2 h3 h4],{'Raw calibration envelope','Snow threshold','Cold cores (T < -2.5 °C)','Warm cores (T >= -2.5 °C)'},'Location','northeast','FontSize',8,'Interpreter','none'); end
    set(ax,'FontSize',10,'Box','on','Layer','top');
end
% Reserve a separate gutter for each row; labels never occupy the central gap.
drawnow;
cb=colorbar(predAxes(2)); cb.Units='normalized'; cb.Position=barPositions(1,:);
ticks=-4:1:floor(cl(2)); cb.Ticks=ticks; cb.TickLabels=compose('%g',10.^ticks);
cb.FontSize=9; ylabel(cb,'Ice area-time per bin (%)');
for j=1:2, set(predAxes(j),'Position',positions(j,:)); end
% Use the manuscript map framework (make_figure3.m), but never inpaint,
% contour-interpolate or regrid the diagnostic values. Project native cell
% corners for flat rendering. A wider latitude limit retains marginal ice.
assert(exist('ncpolarm','file')~=0,'Add the original Figure 3 ncpolarm dependency to the MATLAB path.');
assert(exist('viridis','file')~=0,'Add the original Figure 3 viridis dependency to the MATLAB path.');
% Pale blue at zero (distinct from missing white ocean), dark blue at 100%.
mapCmap=interp1([0 .25 .55 1],[.94 .97 1; .72 .84 .94; .32 .58 .79; .04 .20 .43],linspace(0,1,128));
[edgeLat,edgeLon]=native_corners(xx,yy);
mapAxes=gobjects(4,1);
for m=1:2
    ax=axes(f,'Position',positions(2+m,:)); mapAxes(m)=ax;
    map_panel(ax,MapEff(:,:,m),sprintf('Outside domain (%.1f%%)',Summary.OutsideFullEffective_pct(m)),char('c'+m-1));
    ax=axes(f,'Position',positions(4+m,:)); mapAxes(2+m)=ax;
    map_panel(ax,MapLowOutside(:,:,m),sprintf('Low density and outside (%.1f%%)',Summary.LowAndOutsideFullEffective_pct(m)),char('e'+m-1));
end
% Row-specific legends describe the event, not just its denominator.
drawnow;
for row=1:2
    cb=colorbar(mapAxes(2*row)); cb.Units='normalized'; cb.Position=barPositions(row+1,:);
    cb.Ticks=0:20:100; cb.FontSize=9;
    if row==1, ylabel(cb,'Extrapolation frequency (%)');
    else, ylabel(cb,'Low-density extrapolation (%)'); end
end
for j=1:4, set(mapAxes(j),'Position',positions(j+2,:)); end
drawnow;
exportgraphics(f,fullfile(outFigures,'R04_predictor_coverage.png'),'Resolution',300);
end
fprintf('\nR04 outputs saved under %s\n',revisionDir)

    function T=summarize(label,y,date,idx)
        ww=W(:,:,idx); den=sum(ww(:)); bb=Wbase(:,:,idx); possible=sum(bb(:));
        lw=ww.*low(:,:,idx); ld=sum(lw(:));
        pct=@(mask) 100*sum(ww.*mask(:,:,idx),'all')/den;
        lpct=@(mask) 100*sum(lw.*mask(:,:,idx),'all')/ld;
        err=checkErr(:,:,idx); q=ww>0 & isfinite(err); ew=ww(q); e=err(q);
        bias=sum(ew.*e)/sum(ew); rmse=sqrt(sum(ew.*e.^2)/sum(ew));
        T=table(label,y,date,numel(idx),nnz(ww>0),den/1e6,100*den/possible,100*den/sum(Wv2(:,:,idx),'all'), ...
            pct(outsideAll),pct(valid & ~insideMarginal),pct(sparseInside), ...
            pct(negative),pct(outsideClip),pct(outsideEff),pct(outsideEffExact),pct(low),lpct(outsideAll),lpct(outsideEff), ...
            pct(low & outsideAll),pct(low & outsideEff),bias,rmse, ...
            'VariableNames',{'Month','Year','Date','NFiles','NValidCells','IceAreaTime_Million_km2_days','RetrievalCoverage_pct','MatchedV2AreaTime_pct', ...
            'OutsideFull_pct','OutsideMarginal_pct','SparseInside_pct', ...
            'NegativeFreeboard_pct','OutsideFullClipped_pct','OutsideFullEffective_pct','OutsideFullExactEffective_pct','LowDensity_pct','LowOutsideFull_pct','LowOutsideFullEffective_pct', ...
            'LowAndOutsideFull_pct','LowAndOutsideFullEffective_pct','DensityCheckBias_kgm3','DensityCheckRMSE_kgm3'});
    end
    function map_panel(ax,z,ttl,letter)
        pos=ax.Position; axes(ax); %#ok<LAXES>
        % Same map framework and central longitude as manuscript Figure 3.
        % Latitude 50 rather than 68 retains the analysis' marginal seas.
        evalc("ncpolarm('lat',50,'lon',0);");
        hold(ax,'on');
        % Recolor existing land patches without changing coastline geometry.
        land=findobj(ax,'Type','patch');
        for ii=1:numel(land)
            fc=land(ii).FaceColor;
            if isnumeric(fc) && numel(fc)==3 && all(fc>.55) && any(fc<.98)
                land(ii).FaceColor=[.87 .87 .87];
            end
        end
        % pcolorm draws the native cells from their geographic corners.
        % Last row/column are padding for flat surface face colors only.
        zz=nan(size(edgeLat)); zz(1:end-1,1:end-1)=z;
        hp=pcolorm(edgeLat,edgeLon,zz);
        set(hp,'FaceColor','flat','EdgeColor','none');
        colormap(ax,mapCmap); clim(ax,[0 100]);
        set(ax,'Position',pos);
        title(ax,ttl,'FontWeight','normal','FontSize',11,'Interpreter','none');
        text(ax,.015,.97,['(' letter ')'],'Units','normalized','VerticalAlignment','top','FontWeight','bold','FontSize',11,'Color','k');
    end
end

function A=readgrid(fn,var,sz)
A=double(ncread(fn,var));
assert(isequal(size(A),sz),'Unexpected grid size for %s in %s',var,fn)
end
function K=hull_indices(X)
assert(size(X,1)>=3 && rank(X-mean(X,1))==2,'Insufficient non-collinear calibration points for a two-dimensional hull.')
K=convhull(X(:,1),X(:,2));
end
function F=mapfrac(w,mask,den)
F=100*sum(w.*mask,3)./den; F(den<=0)=NaN;
end
function [x,y,A]=polar_geometry(lat,lon)
% WGS84 polar stereographic, true scale 70 N, central meridian -90.
% Physical grid-cell area approximated using the local conformal map scale
% at the cell center (80 km projected cells). No Mapping Toolbox required.
a=6378.137; e=sqrt(6.6943799901413165e-3); phi=deg2rad(min(lat,89.999999));
phic=deg2rad(70); tc=tan(pi/4-phic/2)/((1-e*sin(phic))/(1+e*sin(phic)))^(e/2);
mc=cos(phic)/sqrt(1-e^2*sin(phic)^2);
t=tan(pi/4-phi/2)./((1-e*sin(phi))./(1+e*sin(phi))).^(e/2);
m=cos(phi)./sqrt(1-e^2*sin(phi).^2);
r=a*mc/tc.*t; k=r./(a*m); r(lat==90)=0;
x=r.*sind(lon+90); y=-r.*cosd(lon+90); A=(80./k).^2;
invalid=~isfinite(lat)|~isfinite(lon)|lat<0|lat>90; x(invalid)=NaN; y(invalid)=NaN; A(invalid)=NaN;
end


function tf=samegrid(a,b,lat,lon)
tf=isequal(size(a),size(lat),size(b),size(lon)) && isequal(isfinite(a),isfinite(lat)) && isequal(isfinite(b),isfinite(lon));
if tf
    q=isfinite(lat); r=isfinite(lon)&abs(lat)<89.99999;
    tf=all(abs(a(q)-lat(q))<1e-5) && all(abs(mod(b(r)-lon(r)+180,360)-180)<1e-5);
end
end

function y=calc(p,x,h,a,capped)
w=min(max((h-p(3))/(p(4)-p(3)),0),1);
lo=p(1)+(p(2)-p(1))*min(max(x/p(5),0),1);
if capped
    hi=a{2}+(a{4}-a{2})*min(max((x-a{1})/(a{3}-a{1}),0),1);
else
    hi=911-20*max(x-.20,0);
end
y=(1-w).*lo+w.*hi;
end

function inside=in_support(C,x,y)
% A saturated sample can collapse onto a line or point. Do not
% inflate it to a polygon; test membership in its actual affine hull.
C=unique(C,'rows'); center=mean(C,1); B=C-center; Q=[x(:),y(:)]-center;
tol=1e-9; r=rank(B,tol);
if r==2
    k=convhull(C(:,1),C(:,2)); inside=inpolygon(x,y,C(k,1),C(k,2));
elseif r==1
    [~,~,V]=svd(B,0); v=V(:,1); t=B*v; u=Q*v;
    inside=reshape(vecnorm(Q-u*v',2,2)<=tol & u>=min(t)-tol & u<=max(t)+tol,size(x));
else
    inside=reshape(vecnorm(Q,2,2)<=tol,size(x));
end
end


function [la,ln]=native_corners(x,y)
% Reconstruct the native regular 80 km projected grid at cell corners.
% The grid is affine in native stereographic coordinates; no data resampling.
[nr,nc]=size(x); [ii,jj]=ndgrid(1:nr,1:nc);
q=isfinite(x)&isfinite(y); M=[ones(nnz(q),1),ii(q),jj(q)];
bx=M\x(q); by=M\y(q);
assert(max(abs(M*bx-x(q)))<.1 && max(abs(M*by-y(q)))<.1, ...
    'Native coordinates are not a regular affine grid within 100 m.');
assert(abs(hypot(bx(2),by(2))-80)<.1 && abs(hypot(bx(3),by(3))-80)<.1, ...
    'Expected native 80 km cell spacing.');
[I,J]=ndgrid(.5:1:nr+.5,.5:1:nc+.5);
X=bx(1)+bx(2)*I+bx(3)*J; Y=by(1)+by(2)*I+by(3)*J;
% Inverse of polar_geometry: WGS84, true scale 70 N, lon0=-90.
a=6378.137; e=sqrt(6.6943799901413165e-3); pc=deg2rad(70);
tc=tan(pi/4-pc/2)/((1-e*sin(pc))/(1+e*sin(pc)))^(e/2);
mc=cos(pc)/sqrt(1-e^2*sin(pc)^2);
t=hypot(X,Y)*tc/(a*mc); phi=pi/2-2*atan(t);
for k=1:10
    phi=pi/2-2*atan(t.*((1-e*sin(phi))./(1+e*sin(phi))).^(e/2));
end
la=rad2deg(phi); ln=mod(atan2d(X,-Y)-90+180,360)-180;
end
