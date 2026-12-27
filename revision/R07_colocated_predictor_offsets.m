function R07_colocated_predictor_offsets
% R07 - Paired core / CryoSat-2 predictor-scale diagnostic.
% Requires R02 outputs and the original core table; no refitting.
% V2p0 dates are interval centers (NetCDF time and time_interval).
% Use containing 80 km projected cell, never search for nearest valid ice.
% Differences are scale/retrieval differences, NOT established biases.
% All density sensitivities use the SAME rounded manuscript 9 cm model.
% Satellite thickness/density are retrieved, not independent observations.
root=fileparts(mfilename('fullpath'));
paths = repo_paths(fileparts(root));
cs2Dir = paths.cs2Biweekly;
res=fullfile(root,'results'); fig=fullfile(root,'figures'); dat=fullfile(root,'data');
if ~isfolder(res), mkdir(res); end
if ~isfolder(fig), mkdir(fig); end
assert(isfolder(cs2Dir),'Missing CS2 directory: %s',cs2Dir);
S=load(fullfile(dat,'R02_snow_model_validation.mat'),'P'); P=S.P;
A=P(P.Model=="DiagnosticFreeboard" & P.SnowProduct=="Measured",:);
B=P(P.Model=="DiagnosticFreeboard" & P.SnowProduct=="MERRA2",:);
assert(numel(unique(A.InputRow))==height(A) && numel(unique(B.InputRow))==height(B));
[tf,j]=ismember(A.InputRow,B.InputRow); assert(all(tf)); B=B(j,:);
L=load(fullfile(root,'..','data','final','snow_model_matchups_with_models.mat'),'D'); D=L.D;
assert(all(A.InputRow>=1 & A.InputRow<=height(D)));
assert(all(string(D.core(A.InputRow))==A.Core),'Core row IDs differ. Rerun R02.');
Q=A(:,{'InputRow','Dataset','CampaignGroup','Core','Date','Season','IceAge','Thickness_m','Temperature_C','Observed_kgm3','MeasuredSnow_m','SnowDensity_kgm3','RawDiagnosticFreeboard_m','DiagnosticFreeboard_m'});
Q.Lat=double(D.lat(A.InputRow)); Q.Lon=double(D.lon(A.InputRow));
Q.CoreGridSnow_m=B.InputSnow_m; Q.HybridRawFB_m=B.RawDiagnosticFreeboard_m; Q.HybridFB_m=B.DiagnosticFreeboard_m;
n=height(Q); Q.Status=repmat("Not matched",n,1); Q.File=strings(n,1); Q.Center=NaT(n,1); Q.IntervalDays=nan(n,1); Q.TimeOffset_days=nan(n,1); Q.Distance_km=nan(n,1); Q.CellIndex=nan(n,1); Q.CellLat=nan(n,1); Q.CellLon=nan(n,1);
files=dir(fullfile(cs2Dir,'**','*_v2p0.nc')); assert(~isempty(files),'No V2p0 files found');
% Read only time metadata first. The actual interval, not filename date,
% determines whether a core can be matched.
center=NaT(numel(files),1); dt=nan(numel(files),1);
fprintf('R07: indexing %d satellite files for %d pack-ice cores.\n',numel(files),n);
for k=1:numel(files)
    fn=fullfile(files(k).folder,files(k).name);
    center(k)=datetime(double(ncread(fn,'time')),'ConvertFrom','posixtime');
    dt(k)=double(ncread(fn,'time_interval'));
end
assert(all(~isnat(center)&isfinite(dt)&dt>0),'Invalid satellite time metadata');
assert(numel(unique(center))==numel(center),'Duplicate satellite dates');
fn=fullfile(files(1).folder,files(1).name);
lat=double(ncread(fn,'latitude')); lon=double(ncread(fn,'longitude'));
[x,y]=polarxy(lat,lon); [cx,cy]=polarxy(Q.Lat,Q.Lon);
% Use identical grid to R04: true scale 70N, central meridian -90, 80 km.
vars={'sea_ice_freeboard','snow_depth','snow_density','sea_ice_concentration','sea_ice_thickness','sea_ice_density','sea_ice_type','radar_freeboard','radar_freeboard_corr','surface_roughness','radar_freeboard_n','radar_freeboard_n_tracks','sea_ice_freeboard_unc','snow_depth_unc','meltwater_load'};
cols={'SatFB_m','SatSnow_m','SatSnowDensity_kgm3','SIC_pct','SatThickness_m','PublishedDensity_kgm3','SatIceType','RadarFB_m','BiasCorrectedRadarFB_m','Roughness_m','RadarSamples','RadarTracks','SatFBUnc_m','SatSnowUnc_m','MeltwaterLoad_m'};
for v=1:numel(cols), Q.(cols{v})=nan(n,1); end
chosen=nan(n,1);
for i=1:n
    if isnat(Q.Date(i)) || ~isfinite(cx(i)) || ~isfinite(cy(i)), Q.Status(i)="Invalid core date/location"; continue; end
    offset=days(Q.Date(i)-center); candidates=find(abs(offset)<=dt/2);
    if isempty(candidates), Q.Status(i)="No temporal coverage"; continue; end
    [~,a]=min(abs(offset(candidates))); k=candidates(a);
    dd=hypot(x-cx(i),y-cy(i)); dd(~isfinite(dd))=Inf; [dist,ix]=min(dd(:));
    if ~isfinite(dist) || abs(x(ix)-cx(i))>40.01 || abs(y(ix)-cy(i))>40.01
        Q.Status(i)="Outside grid"; continue;
    end
    chosen(i)=k; Q.File(i)=string(files(k).name); Q.Center(i)=center(k); Q.IntervalDays(i)=dt(k); Q.TimeOffset_days(i)=offset(k); Q.Distance_km(i)=dist; Q.CellIndex(i)=ix; Q.CellLat(i)=lat(ix); Q.CellLon(i)=lon(ix);
end
for k=reshape(unique(chosen(isfinite(chosen))),1,[])
    fn=fullfile(files(k).folder,files(k).name); ii=find(chosen==k); ix=Q.CellIndex(ii);
    assert(isequaln(double(ncread(fn,'latitude')),lat) && isequaln(double(ncread(fn,'longitude')),lon),'Grid changes in %s',fn);
    for v=1:numel(vars)
        z=double(ncread(fn,vars{v})); assert(isequal(size(z),size(lat)),'Unexpected field shape: %s',vars{v}); Q.(cols{v})(ii)=z(ix);
    end
    Q.Status(ii)="Matched";
end
bad=Q.Status=="Matched" & (~isfinite(Q.SatFB_m) | ~isfinite(Q.SatSnow_m) | Q.SatSnow_m<0 | ~isfinite(Q.SIC_pct) | Q.SIC_pct<15 | Q.SIC_pct>100 | ~isfinite(Q.SatThickness_m) | Q.SatThickness_m<=0);
Q.Status(bad)="No valid retrieval in containing cell";
valid=Q.Status=="Matched" & isfinite(Q.RawDiagnosticFreeboard_m) & isfinite(Q.HybridRawFB_m) & isfinite(Q.MeasuredSnow_m) & Q.MeasuredSnow_m>=0 & isfinite(Q.Observed_kgm3);
Q.Status(Q.Status=="Matched" & ~valid)="Incomplete core predictors";
% Raw freeboards for offset analysis. Clip only inside density formula.
Q.SnowOffset_cm=100*(Q.SatSnow_m-Q.MeasuredSnow_m);
Q.FBOffset_cm=100*(Q.SatFB_m-Q.RawDiagnosticFreeboard_m);
Q.HybridOffset_cm=100*(Q.SatFB_m-Q.HybridRawFB_m);
Q.SnowProductDifference_cm=100*(Q.SatSnow_m-Q.CoreGridSnow_m);
Q.SnowLoadingShift_cm=100*(Q.HybridRawFB_m-Q.RawDiagnosticFreeboard_m);
Q.RadarPropagationShift_cm=100*(Q.SatFB_m-Q.BiasCorrectedRadarFB_m);
% Factorial predictor swap; same 9 cm threshold in all four cases, so
% differences isolate input changes, not coefficient changes.
Q.Local9=estimate(Q.RawDiagnosticFreeboard_m,Q.MeasuredSnow_m,.09);
Q.SnowOnly9=estimate(Q.RawDiagnosticFreeboard_m,Q.SatSnow_m,.09);
Q.FBOnly9=estimate(Q.SatFB_m,Q.MeasuredSnow_m,.09);
Q.Satellite9=estimate(Q.SatFB_m,Q.SatSnow_m,.09);
Q.Hybrid9=estimate(Q.HybridRawFB_m,Q.CoreGridSnow_m,.09);
Q.Local5=estimate(Q.RawDiagnosticFreeboard_m,Q.MeasuredSnow_m,.05);
% Order-averaged contributions sum exactly to Satellite9 - Local9.
Q.SnowContribution=.5*((Q.SnowOnly9-Q.Local9)+(Q.Satellite9-Q.FBOnly9));
Q.FBContribution=.5*((Q.FBOnly9-Q.Local9)+(Q.Satellite9-Q.SnowOnly9));
Q.TotalChange=Q.Satellite9-Q.Local9; Q.SatelliteMinusHybrid=Q.Satellite9-Q.Hybrid9;
Q.LocalCovered=Q.MeasuredSnow_m>=.05; Q.GridCovered=Q.SatSnow_m>=.09;
Q.Valid=valid;
% Retain every core, including failed matches, in the output table.
writetable(Q,fullfile(res,'R07_core_matchups.csv'));
disp(groupsummary(Q,'Status'));
if ~any(valid), warning('No valid paired matches; inspect CSV status.'); return; end
% Cell/interval-balanced weights prevent repeated cores in one grid cell
% from dominating the pooled comparison. Also retain unweighted means.
Q.CellTimeGroup=nan(n,1); Q.CellTimeGroup(valid)=findgroups(Q.Center(valid),Q.CellIndex(valid));
keys={"All",repmat("All",n,1);"Campaign",Q.CampaignGroup;"Season",Q.Season;"IceAge",Q.IceAge;"Thermal",repmat("Warmer",n,1)};
keys{5,2}(Q.Temperature_C< -2.5)="Cold";
Summary=table();
for g=1:size(keys,1)
    labels=unique(keys{g,2}(valid));
    for l=reshape(labels,1,[])
        q=valid & keys{g,2}==l; ids=Q.CellTimeGroup(q); [~,~,jj]=unique(ids); cnt=accumarray(jj,1); w=1./cnt(jj); w=w/sum(w);
        a=Q.SnowOffset_cm(q); b=Q.FBOffset_cm(q); c=Q.HybridOffset_cm(q); e=Q.TotalChange(q);
        z=table(string(keys{g,1}),l,nnz(q),numel(cnt),mean(a),mean(b),sum(w.*a),sum(w.*b),mean(c),100*mean(a>0 & b>0),mean(Q.SnowContribution(q)),mean(Q.FBContribution(q)),mean(e),mean(Q.SatelliteMinusHybrid(q)),mean(Q.Satellite9(q)-Q.Observed_kgm3(q)),sqrt(mean((Q.Satellite9(q)-Q.Observed_kgm3(q)).^2)), ...
            'VariableNames',{'Grouping','Group','NCores','NCellIntervals','SnowOffset_cm','FBOffset_cm','CellBalancedSnow_cm','CellBalancedFB_cm','SatelliteMinusHybridFB_cm','BothPositive_pct','SnowDensityContribution','FBDensityContribution','TotalDensityChange','SatelliteMinusHybridDensity','SatelliteMinusCoreDensity','SatelliteCoreRMSE'});
        Summary=[Summary;z]; %#ok<AGROW>
    end
end
disp(Summary); writetable(Summary,fullfile(res,'R07_offset_summary.csv')); writetable(Q,fullfile(res,'R07_core_matchups.csv'));
save(fullfile(dat,'R07_colocated_predictor_offsets.mat'),'Q','Summary');
% Compact three-panel plot: joint offset, three predictor representations,
% and the density consequences. No regression or extrapolated corrections.
% Publication response uses no figure from this diagnostic.
% Set to true only for optional exploratory plotting.
makeExtraPlot = false;
if makeExtraPlot
f=figure('Color','w','Units','centimeters','Position',[2 2 23 8]); tl=tiledlayout(f,1,3,'TileSpacing','compact','Padding','compact');
a=nexttile(tl); hold(a,'on'); xline(a,0,':','Color',[.6 .6 .6]); yline(a,0,':','Color',[.6 .6 .6]); scatter(a,Q.SnowOffset_cm(valid),Q.FBOffset_cm(valid),25,Q.Temperature_C(valid),'filled'); xlabel(a,'Snow difference (cm)'); ylabel(a,'Freeboard difference (cm)'); title(a,'(a) Satellite minus local'); cb=colorbar(a); cb.Label.String='Ice temperature (°C)';
a=nexttile(tl); hold(a,'on'); for i=find(valid)'; plot(a,100*[Q.RawDiagnosticFreeboard_m(i),Q.HybridRawFB_m(i),Q.SatFB_m(i)],100*[Q.MeasuredSnow_m(i),Q.CoreGridSnow_m(i),Q.SatSnow_m(i)],'-','Color',[.85 .85 .85],'HandleVisibility','off'); end
scatter(a,100*Q.RawDiagnosticFreeboard_m(valid),100*Q.MeasuredSnow_m(valid),18,[.2 .2 .2],'filled','DisplayName','Local'); scatter(a,100*Q.HybridRawFB_m(valid),100*Q.CoreGridSnow_m(valid),22,[.85 .45 .15],'DisplayName','Hybrid'); scatter(a,100*Q.SatFB_m(valid),100*Q.SatSnow_m(valid),22,[.15 .45 .7],'filled','DisplayName','Satellite'); xlabel(a,'Ice freeboard (cm)'); ylabel(a,'Snow thickness (cm)'); title(a,'(b) Paired predictors'); legend(a,'Location','best','Box','off');
a=nexttile(tl); hold(a,'on'); yline(a,0,':','Color',[.6 .6 .6]); scatter(a,Q.SnowContribution(valid),Q.FBContribution(valid),25,Q.Temperature_C(valid),'filled'); xline(a,0,':','Color',[.6 .6 .6]); xlabel(a,'Snow contribution (kg m^{-3})'); ylabel(a,'Freeboard contribution (kg m^{-3})'); title(a,'(c) Density sensitivity'); colormap(f,parula(256));
set(findall(f,'Type','axes'),'FontName','Arial','FontSize',10,'Box','on','TickDir','out');
exportgraphics(f,fullfile(fig,'R07_colocated_predictor_offsets.png'),'Resolution',300);
end
fprintf('R07 complete: %d/%d matched cores, %d distinct cell-intervals.\n',nnz(valid),n,numel(unique(Q.CellTimeGroup(valid))));
fprintf('No density refitting. Satellite minus core density is a scale comparison, not regional validation.\n');
end
function rho=estimate(hf,hs,crit)
ok=isfinite(hf)&isfinite(hs)&hs>=0; rho=nan(size(hf)); x=max(hf(ok),0); w=min(hs(ok)/crit,1); rho(ok)=(1-w).*(865+125*min(x,.28))+w.*(911-20*max(x-.20,0));
end
function [x,y]=polarxy(lat,lon)
a=6378.137; e=sqrt(6.6943799901413165e-3); phi=deg2rad(min(lat,89.999999)); phic=deg2rad(70); tc=tan(pi/4-phic/2)/((1-e*sin(phic))/(1+e*sin(phic)))^(e/2); mc=cos(phic)/sqrt(1-e^2*sin(phic)^2); t=tan(pi/4-phi/2)./((1-e*sin(phi))./(1+e*sin(phi))).^(e/2); r=a*mc/tc.*t; r(lat==90)=0; x=r.*sind(lon+90); y=-r.*cosd(lon+90); bad=~isfinite(lat)|~isfinite(lon)|lat<0|lat>90; x(bad)=NaN; y(bad)=NaN;
end
