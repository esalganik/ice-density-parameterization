function R04d_satellite_predictor_coverage
% R04d - Regional predictor coverage using actual satellite matchups.
% GRL revision: compare the numerical calibration domain with the
% regional predictor conditions associated with the same core samples.
%
% Inputs (existing outputs in revision/data):
%   R04_predictor_coverage.mat (R04 v5)
%   R07_colocated_predictor_offsets.mat
% No NetCDF rereading, new matchups, density refitting or empirical shifts.
% Retain all original R04 files; outputs have a separate R04d prefix.
%
% Three convex hulls:
%   1. Hybrid full: actual fitted predictors, all eligible cores.
%   2. Hybrid matched: identical fitted predictors, matched cores only.
%   3. Satellite matched: actual CS2 FB + CS2-grid MERRA-2 SM-LG snow
%      for those same matched cores.
% Native FB uses the actual calibration convention (clipped at zero) for
% the hybrid domains and the unmodified retrieved FB for the satellite
% domain. Snow is uncapped for the main raw-space coverage comparison.
% Negative satellite freeboards are retained. The sensitivity table also
% reports both snow capping at 9 cm and FB clipping at zero.
% Convex hull inclusion is geometric coverage, not density validation.
% Maps show area-time-weighted occurrence on the native R04 grid.
% No assertion is made that regional predictor differences are biases.
% Figure revision: one common map colorbar and explicit low-density denominators.

root = fileparts(mfilename('fullpath'));
dat = fullfile(root,'data'); res = fullfile(root,'results');
fig = fullfile(root,'figures');
if ~isfolder(res), mkdir(res); end
if ~isfolder(fig), mkdir(fig); end

% Default: consistent uncapped snow/native-FB domain in scatter and maps.
% Change to "Snow capped" to display the 9 cm-capped sensitivity instead.
plotMode = "Raw";
assert(ismember(plotMode,["Raw","Snow capped"]));

f04 = fullfile(dat,'R04_predictor_coverage.mat');
f07 = fullfile(dat,'R07_colocated_predictor_offsets.mat');
assert(isfile(f04),'Missing R04 output. Run original R04 v5 first.');
assert(isfile(f07),'Missing R07 output. Run R07 first.');
S = load(f04,'C','HF','HS','valid','W','D','RHOms','low','threshold', ...
    'snowCrit','lat','lon','xx','yy','insideAll','insideEff');
R = load(f07,'Q'); C = S.C; Q = R.Q;
assert(isequal(size(S.HF),size(S.HS),size(S.valid),size(S.W),size(S.RHOms),size(S.low)), ...
    'R04 field sizes differ. Use original R04 v5 output.');
assert(size(S.HF,3)==numel(S.D),'R04 date dimension differs.');
assert(all(isfinite(S.W(:))) && all(S.W(:)>=0),'Invalid R04 weights.');
assert(all(S.W(~S.valid)==0),'R04 invalid cells have nonzero weights.');
assert(all(isfinite(S.HF(S.valid))) && all(isfinite(S.HS(S.valid))) && ...
    all(S.HS(S.valid)>=0),'Nonfinite/negative snow in valid R04 cells.');
assert(all(S.low(:)==(S.valid(:)&S.RHOms(:)<S.threshold)), ...
    'Stored low-density mask is inconsistent with S2026 and threshold.');
assert(abs(S.snowCrit-.09)<1e-12 && S.threshold==890,'Unexpected R04 thresholds.');
assert(numel(unique(C.InputRow))==height(C),'Duplicate R04 core IDs.');
assert(numel(unique(Q.InputRow))==height(Q),'Duplicate R07 core IDs.');
[tf,j] = ismember(C.InputRow,Q.InputRow);
assert(all(tf) && height(C)==height(Q),'R04/R07 core populations differ.');
Q = Q(j,:); % enforce exact R04 order, never match by row position alone
assert(all(string(C.Core)==string(Q.Core)) && all(C.Date==Q.Date), ...
    'R04 and R07 core identities/dates differ.');
cal = [C.DiagnosticFreeboard_m C.InputSnow_m];
assert(all(isfinite(cal),'all') && all(cal(:,2)>=0) && all(cal(:,1)>=0), ...
    'Invalid fitted R04 predictor values.');
assert(all(abs(cal(:,1)-Q.HybridFB_m)<1e-10) && ...
    all(abs(cal(:,2)-Q.CoreGridSnow_m)<1e-10), ...
    'R04 and R07 fitted hybrid predictors differ.');
matched = Q.Valid;
assert(islogical(matched) && any(matched),'No valid R07 matchups.');
M = Q(matched,:);
sat = [M.SatFB_m M.SatSnow_m];
assert(all(isfinite(sat),'all') && all(sat(:,2)>=0) && ...
    all(isfinite(M.CellTimeGroup)), 'Invalid matched satellite predictors.');
assert(all(isfinite(M.Temperature_C)),'Missing temperature in matched subset.');
[~,iCell,cellGroup] = unique(M.CellTimeGroup);
% Repeated cores in the same satellite cell/interval must have identical
% predictors; the hull itself uses unique points, not duplicate weights.
for i=1:numel(iCell)
    t=sat(cellGroup==i,:);
    assert(all(abs(t-t(1,:))<1e-10,'all'),'Inconsistent predictors within a cell-interval.');
end
fprintf('R04d: %d full hybrid cores; %d common matched cores; %d unique cell-intervals.\n', ...
    height(C),height(M),numel(iCell));
fprintf('Full hybrid FB range %.3f to %.3f m; satellite matchup FB %.3f to %.3f m.\n', ...
    min(cal(:,1)),max(cal(:,1)),min(sat(:,1)),max(sat(:,1)));

%% Domains and coverage calculations
% Primary domain: native FB convention and uncapped snow.
% Second: cap snow only, exactly as original R04 effective domain.
% Third: cap snow and clip negative FB in BOTH reference and application.
% Neither snow-capped mode implies full model equivalence or validation.
DomainNames = ["Hybrid full";"Hybrid matched";"Satellite matched"];
ModeNames = ["Raw";"Snow capped";"Snow capped + FB clipped"];
Xref = {cal,cal(matched,:),sat};
Ncores = [height(C);height(M);height(M)];
Ncell = [NaN;numel(iCell);numel(iCell)];
valid = S.valid; W=S.W; low=S.low; HF=S.HF; HS=S.HS;
months=[2 7]; names=["February" "July"];
assert(all(ismember(month(S.D),months)) && all(ismember(months,month(S.D))), ...
    'Expected the original February/July R04 fields.');
idx=find(valid); qry=[HF(idx) HS(idx)];
assert(~isempty(idx),'No valid satellite cells.');
Outside = cell(3,3); Ref = cell(3,3); Hull = cell(3,3);
DomainInfo=table(); Summary=table(); Annual=table();
MapOutside=cell(3,3); MapLowOutside=cell(3,3);
for k=1:3
    xxq = transform(qry,k,S.snowCrit);
    for d=1:3
        X = transform(Xref{d},k,S.snowCrit);
        U = unique(X,'rows');
        assert(size(U,1)>=3 && rank(U-mean(U,1))==2, ...
            'Degenerate %s %s hull. Do not inflate support.',DomainNames(d),ModeNames(k));
        K = convhull(U(:,1),U(:,2)); Ref{d,k}=U; Hull{d,k}=K;
        in = inpolygon(xxq(:,1),xxq(:,2),U(K,1),U(K,2));
        out = false(size(valid)); out(idx)=~in; Outside{d,k}=out;
        DomainInfo=[DomainInfo;table(DomainNames(d),ModeNames(k),Ncores(d),Ncell(d),size(U,1), ...
            min(X(:,1)),max(X(:,1)),min(X(:,2)),max(X(:,2)),polyarea(U(K,1),U(K,2)), ...
            'VariableNames',{'Domain','Space','NCores','NCellIntervals','NUniquePredictors', ...
            'MinFB_m','MaxFB_m','MinSnow_m','MaxSnow_m','HullArea_m2'})]; %#ok<AGROW>
        mp=nan([size(S.lat) 2]); ml=mp;
        for m=1:2
            im=month(S.D)==months(m); ww=W(:,:,im); den=sum(ww,3);
            mp(:,:,m)=mapfrac(ww,out(:,:,im),den);
            ml(:,:,m)=mapfrac(ww,out(:,:,im)&low(:,:,im),den);
            Summary=[Summary; summarize(names(m),NaN,im,d,k)]; %#ok<AGROW>
            for yr=reshape(unique(year(S.D(im))),1,[])
                iy=im & year(S.D)==yr;
                Annual=[Annual; summarize(names(m),yr,iy,d,k)]; %#ok<AGROW>
            end
        end
        MapOutside{d,k}=mp; MapLowOutside{d,k}=ml;
    end
end
% Reproduce the original full hybrid masks before interpreting changes.
assert(isfield(S,'insideAll') && isfield(S,'insideEff'), ...
    'R04 v5 baseline masks missing.');
nRaw=nnz(xor(Outside{1,1},valid & ~S.insideAll));
nCap=nnz(xor(Outside{1,2},valid & ~S.insideEff));
fprintf('Original R04 mask differences (raw / snow capped): %d / %d cells.\n',nRaw,nCap);
if nRaw>0 || nCap>0
    warning('Baseline masks differ: inspect floating-point hull boundaries or R04 input version before reporting.');
end

%% Isolate sample selection vs paired predictor-space displacement
% All percentages use the same R04 valid ice-area-time denominator.
% Differences are percentage points, not relative percentage changes.
Contrast=table();
for k=1:3
    for m=1:2
        t=Summary(Summary.Space==ModeNames(k)&Summary.Month==names(m),:);
        [ok,ix]=ismember(DomainNames,t.Domain); assert(all(ok)); t=t(ix,:);
        u=t.Outside_pct; v=t.LowAndOutside_pct;
        Contrast=[Contrast;table(names(m),ModeNames(k),u(1),u(2),u(3), ...
            u(2)-u(1),u(3)-u(2),u(3)-u(1),v(1),v(2),v(3), ...
            v(2)-v(1),v(3)-v(2),v(3)-v(1), ...
            'VariableNames',{'Month','Space','OutsideFullHybrid_pct','OutsideMatchedHybrid_pct', ...
            'OutsideSatellite_pct','SelectionDifference_pp','PairedScaleDifference_pp','TotalDifference_pp', ...
            'LowOutsideFullHybrid_pct','LowOutsideMatchedHybrid_pct','LowOutsideSatellite_pct', ...
            'LowSelectionDifference_pp','LowPairedScaleDifference_pp','LowTotalDifference_pp'})]; %#ok<AGROW>
    end
end
% Threshold-specific observational counts are descriptive, not new hulls.
% In particular, a year-round hull does not establish cold-low-snow support.
Regimes=table();
for d=1:3
    if d==1, T=C.Temperature_C; Y=C.Observed_kgm3;
    else, T=M.Temperature_C; Y=M.Observed_kgm3; end
    ss=Xref{d}(:,2);
    groups={ss<=.01,ss>.01&ss<S.snowCrit,ss>=S.snowCrit};
    labels=["Snow <=1 cm";"Snow >1 to <9 cm";"Snow >=9 cm"];
    for g=1:3
        z=groups{g};
        Regimes=[Regimes;table(DomainNames(d),labels(g),nnz(z),nnz(z&T< -2.5), ...
            nnz(z&T>=-2.5),nnz(z&Y<S.threshold), ...
            'VariableNames',{'Domain','SnowRegime','NCores','NCold','NWarmer','NObservedLowDensity'})]; %#ok<AGROW>
    end
end
fprintf('\nPooled coverage (all domains, same valid area-time denominator):\n');
disp(Summary(:,{'Month','Space','Domain','Outside_pct','LowAndOutside_pct','OutsideAmongLow_pct'}));
fprintf('\nDifferences in percentage points: sampling selection vs paired scale displacement:\n');
disp(Contrast);
fprintf('\nCore observations within each predictor regime (not regional density validation):\n'); disp(Regimes);
writetable(Summary,fullfile(res,'R04d_monthly_summary.csv'));
writetable(Annual,fullfile(res,'R04d_annual_summary.csv'));
writetable(Contrast,fullfile(res,'R04d_domain_comparison.csv'));
writetable(DomainInfo,fullfile(res,'R04d_domain_info.csv'));
writetable(Regimes,fullfile(res,'R04d_snow_regimes.csv'));
writetable(M,fullfile(res,'R04d_matched_cores.csv'));
save(fullfile(dat,'R04d_satellite_predictor_coverage.mat'), ...
    'Summary','Annual','Contrast','DomainInfo','Regimes','DomainNames','ModeNames', ...
    'Xref','Ref','Hull','Outside','MapOutside','MapLowOutside','matched','M','-v7.3');

% Publication response uses no figure from this diagnostic.
% Set to true only for optional exploratory plotting.
makeExtraPlot = false;
if makeExtraPlot
%% Six-panel figure: consistent predictor space in all panels
k=find(ModeNames==plotMode); assert(isscalar(k));
Xq=transform(qry,k,S.snowCrit);
% Use all valid data for histogram normalization. Plot limits may zoom
% extreme satellite values but never exclude reference hull vertices.
allref=vertcat(Ref{:,k});
xlo=min([0;Xq(:,1);allref(:,1)]); xhi=max([.01;Xq(:,1);allref(:,1)]);
yhi=max([.01;Xq(:,2);allref(:,2)]);
xe=linspace(xlo,xhi,71); ye=linspace(0,yhi,71);
% If capped, the plateau values fall in the last bin (discretize includes
% the last edge). Report the effective-space histogram, not raw snow.
H=cell(1,2); maxH=-Inf;
for m=1:2
    im=month(S.D)==months(m); h=HF(:,:,im); s=HS(:,:,im); ww=W(:,:,im); q=ww>0;
    Z=transform([h(q),s(q)],k,S.snowCrit);
    ix=discretize(Z(:,1),xe); iy=discretize(Z(:,2),ye); v=ww(q);
    assert(all(isfinite(ix)&isfinite(iy)),'Histogram excludes valid retrievals.');
    z=accumarray([iy ix],v,[numel(ye)-1 numel(xe)-1],@sum,0);
    z=100*z/sum(v); z(z<=0)=NaN; H{m}=log10(z);
    maxH=max(maxH,max(H{m}(:),[],'omitnan'));
end
cl=[-4 max(0,maxH)];
f=figure('Color','w','Units','centimeters','Position',[2 2 27 30]);
positions=[.085 .735 .365 .185; .49 .735 .365 .185; ...
           .085 .390 .365 .280; .49 .390 .365 .280; ...
           .085 .035 .365 .285; .49 .035 .365 .285];
barPositions=[.885 .735 .016 .185; .885 .035 .016 .635];
colors=[.30 .30 .30; .15 .42 .72; .00 .47 .32];
styles={':','--','-'};
matchX=transform(sat,k,S.snowCrit); cold=M.Temperature_C< -2.5;
% Show actual satellite matchups, not local/hybrid points mislabelled as
% regional observations. All three hulls are retained for comparison.
predAxes=gobjects(2,1);
for m=1:2
    ax=axes(f,'Position',positions(m,:)); predAxes(m)=ax; hold(ax,'on');
    z=H{m}; imagesc(ax,(xe(1:end-1)+xe(2:end))/2,(ye(1:end-1)+ye(2:end))/2,z,'AlphaData',isfinite(z));
    set(ax,'YDir','normal','Color','w'); colormap(ax,flipud(gray(256))); caxis(ax,cl);
    hh=gobjects(3,1);
    for d=1:3
        U=Ref{d,k}; K=Hull{d,k};
        lw=1.8; if d==3,lw=2.5;end
        hh(d)=plot(ax,U(K,1),U(K,2),styles{d},'Color',colors(d,:),'LineWidth',lw);
    end
    hc=scatter(ax,matchX(cold,1),matchX(cold,2),24,[.12 .43 .76],'filled','MarkerEdgeColor','w');
    hw=scatter(ax,matchX(~cold,1),matchX(~cold,2),27,[.90 .36 .12],'^','filled','MarkerEdgeColor','w');
    yline(ax,S.snowCrit,'--','9 cm','Color',[.4 .4 .4],'LineWidth',.9,'HandleVisibility','off');
    xlim(ax,[min(-.025,min(allref(:,1))-.01),max(.50,max(allref(:,1))+.01)]);
    if k==1, ylim(ax,[0 max(.60,max(allref(:,2))+.01)]);
    else, ylim(ax,[0 S.snowCrit+.01]); end
    xlabel(ax,'Ice freeboard (m)');
    if m==1
        if k==1, ylabel(ax,'Snow thickness (m)'); else, ylabel(ax,'Capped snow thickness (m)'); end
    else, ax.YTickLabel={}; end
    if k==1, ttl=names(m); else, ttl=names(m)+" (snow capped)"; end
    title(ax,char(ttl),'FontWeight','normal','FontSize',12);
    text(ax,.015,.97,sprintf('(%c)','a'+m-1),'Units','normalized','VerticalAlignment','top','FontWeight','bold','FontSize',11);
    set(ax,'FontName','Arial','FontSize',10,'Box','on','Layer','top');
    if m==1
        labels={sprintf('Hybrid, all (%d)',height(C)),sprintf('Hybrid, matched (%d)',height(M)), ...
            sprintf('Satellite, matched (%d)',height(M)),sprintf('Cold matchup (%d)',nnz(cold)), ...
            sprintf('Warmer matchup (%d)',nnz(~cold))};
        lg=legend(ax,[hh;hc;hw],labels,'Orientation','horizontal','NumColumns',3,'Box','off','FontSize',9);
        lg.Units='normalized'; lg.Position=[.085 .955 .77 .042];
    end
end
drawnow;
cb=colorbar(predAxes(2)); cb.Units='normalized'; cb.Position=barPositions(1,:);
ticks=-4:1:floor(cl(2)); cb.Ticks=ticks; cb.TickLabels=compose('%g',10.^ticks);
cb.FontSize=9; ylabel(cb,'Ice area-time per bin (%)');
for m=1:2, predAxes(m).Position=positions(m,:); end
assert(exist('ncpolarm','file')~=0,'Add the original R04 ncpolarm dependency to the MATLAB path.');
mapCmap=interp1([0 .25 .55 1],[.94 .97 1; .72 .84 .94; .32 .58 .79; .04 .20 .43],linspace(0,1,128));
[edgeLat,edgeLon]=native_corners(S.xx,S.yy);
mapAxes=gobjects(4,1);
% Maps use only the satellite matchup envelope, and the SAME transform as
% panels (a,b). Original hybrid maps remain available in original R04.
for m=1:2
    row=Summary(Summary.Month==names(m)&Summary.Domain=="Satellite matched"&Summary.Space==plotMode,:);
    assert(height(row)==1);
    mp=MapOutside{3,k}; ml=MapLowOutside{3,k};
    ax=axes(f,'Position',positions(2+m,:)); mapAxes(m)=ax;
    map_panel(ax,mp(:,:,m),sprintf('Outside satellite hull: %.1f%% of all',row.Outside_pct),char('c'+m-1));
    ax=axes(f,'Position',positions(4+m,:)); mapAxes(2+m)=ax;
    map_panel(ax,ml(:,:,m),{sprintf('Low density and outside: %.1f%% of all',row.LowAndOutside_pct), ...
        sprintf('%.1f%% of low-density predictions',row.OutsideAmongLow_pct)},char('e'+m-1));
end
drawnow;
% All four maps use exactly the same per-cell frequency scale (0--100%).
cb=colorbar(mapAxes(4)); cb.Units='normalized'; cb.Position=barPositions(2,:);
cb.Ticks=0:20:100; cb.FontSize=10;
ylabel(cb,'Occurrence (% of valid ice area-time)');
for j=1:4, mapAxes(j).Position=positions(j+2,:); end
drawnow;
if k==1, outname='R04d_satellite_predictor_coverage.png';
else, outname='R04d_satellite_predictor_coverage_snow_capped.png'; end
exportgraphics(f,fullfile(fig,outname),'Resolution',300);
end
fprintf('\nR04d complete (%s figure). Original R04 and density coefficients unchanged.\n',plotMode);
fprintf('Coverage is geometric and year-round; it does not establish regional density accuracy.\n');

    function T=summarize(label,yr,im,d,k)
        ww=W(:,:,im); oo=Outside{d,k}(:,:,im); ll=low(:,:,im);
        den=sum(ww,'all'); ld=sum(ww.*ll,'all');
        T=table(label,yr,DomainNames(d),ModeNames(k),Ncores(d),nnz(ww>0),den/1e6, ...
            100*sum(ww.*oo,'all')/den,100*ld/den,100*sum(ww.*oo.*ll,'all')/den, ...
            100*sum(ww.*oo.*ll,'all')/ld, ...
            'VariableNames',{'Month','Year','Domain','Space','NCores','NValidCells', ...
            'IceAreaTime_Million_km2_days','Outside_pct','LowDensity_pct','LowAndOutside_pct','OutsideAmongLow_pct'});
    end
    function map_panel(ax,z,ttl,letter)
        pos=ax.Position; axes(ax); %#ok<LAXES>
        evalc("ncpolarm('lat',50,'lon',0);"); hold(ax,'on');
        land=findobj(ax,'Type','patch');
        for ii=1:numel(land)
            fc=land(ii).FaceColor;
            if isnumeric(fc) && numel(fc)==3 && all(fc>.55) && any(fc<.98)
                land(ii).FaceColor=[.87 .87 .87];
            end
        end
        zz=nan(size(edgeLat)); zz(1:end-1,1:end-1)=z;
        hp=pcolorm(edgeLat,edgeLon,zz); set(hp,'FaceColor','flat','EdgeColor','none');
        colormap(ax,mapCmap); clim(ax,[0 100]); set(ax,'Position',pos);
        title(ax,ttl,'FontWeight','normal','FontSize',11,'Interpreter','none');
        text(ax,.015,.97,['(' letter ')'],'Units','normalized','VerticalAlignment','top', ...
            'FontWeight','bold','FontSize',11,'Color','k');
    end
end

function X=transform(X,k,h)
if k>=2, X(:,2)=min(X(:,2),h); end
if k==3, X(:,1)=max(X(:,1),0); end
end

function F=mapfrac(w,mask,den)
F=100*sum(w.*mask,3)./den; F(den<=0)=NaN;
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
