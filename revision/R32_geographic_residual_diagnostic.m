function R = R32_geographic_residual_diagnostic()
% R32_GEOGRAPHIC_RESIDUAL_DIAGNOSTIC (refined regional check)
% Descriptive geography of ORIGINAL R01 temperature--thickness LOCO errors.
% INPUT: revision/results/R01_core_predictions.csv (run R01 first).
% No fitting or changes to density coefficients / original predictions.
%
% Two independent, outcome-blind geographic partitions:
%   A. Predeclared latitude/longitude regions (see geographic_regions).
%   B. Geographic clustering of unit-sphere coordinates (K = 3 and 4).
% Regions/clusters are NOT selected to reduce model residuals.
% Adequacy: >=10 cores and >=2 campaigns with >=3 cores EACH.
% Campaigns (not ice-age subsets) are the independent LOCO folds.
% Bias convention: prediction minus observed density (kg m^-3).
%
% NEW OUTPUTS ONLY: a timestamped folder under
%                   revision/results/R32_geographic_residual_refined/
%                   revision/figures/R32_geographic_residual_refined_*.png
% Existing R32 output files are not changed.

revisionDir = fileparts(mfilename('fullpath'));
inputFile = fullfile(revisionDir,'results','R01_core_predictions.csv');
assert(isfile(inputFile),['Missing ' inputFile '. Run R01 first.']);
P = readtable(inputFile,'TextType','string');
required = ["CampaignGroup","Setting","Lat","Lon","Observed_kgm3", ...
    "LOCO_kgm3","Temperature_C","Thickness_m","Season","IceAgeGroup"];
missing = setdiff(required,string(P.Properties.VariableNames));
assert(isempty(missing),'R01 output is missing: %s',strjoin(missing,', '));

% Match R01 Arctic Ocean analysis (including CIRFA22, excluding Svalbard).
keep = string(P.Setting) ~= "Svalbard landfast" & ...
    isfinite(P.Lat) & isfinite(P.Lon) & ...
    isfinite(P.Observed_kgm3) & isfinite(P.LOCO_kgm3) & ...
    P.Lat>=-90 & P.Lat<=90;
D=P(keep,:);
assert(~isempty(D),'No eligible geolocated R01 LOCO predictions.');
D.Lon180=mod(double(D.Lon)+180,360)-180;
D.Residual_kgm3=double(D.LOCO_kgm3)-double(D.Observed_kgm3);
D.Campaign=normalize_campaign(string(D.CampaignGroup));
assert(~any(ismissing(D.Campaign) | D.Campaign==""), ...
    'Missing campaign names.');

% Fixed geographical sectors combining latitude and longitude.
D.PhysicalRegion=geographic_regions(double(D.Lat),D.Lon180);

% Coordinate-only sensitivity: deterministic spherical k-means with
% multiple starts. 3- and 4-cluster partitions are reported separately.
lat=double(D.Lat); lon=D.Lon180;
xyz=[cosd(lat).*cosd(lon),cosd(lat).*sind(lon),sind(lat)];
clusterK=[3,4];
for j=1:numel(clusterK)
    k=clusterK(j);
    idx=spherical_clusters(xyz,k);
    if k==3
        D.GeoCluster3=string(compose('Geo cluster %d',idx));
    else
        D.GeoCluster4=string(compose('Geo cluster %d',idx));
    end
end

% Each scheme is analyzed with the identical residuals and adequacy rules.
minCores=10; minPerCampaign=3; minSupportedCampaigns=2;
nBoot=2000; rngSeed=32400;
regions = ["Central Arctic (>=85N)", ...
    "Eurasian Basin (80-85N)","Fram/Greenland gateway", ...
    "Barents/Svalbard sector","Other Arctic / unclassified"];
S1=summarize_groups(D,D.PhysicalRegion,regions,"Physical", ...
    minCores,minPerCampaign,minSupportedCampaigns,nBoot,rngSeed);
S3=summarize_groups(D,D.GeoCluster3,string(compose('Geo cluster %d',(1:3)')), ...
    "Cluster3",minCores,minPerCampaign,minSupportedCampaigns,nBoot,rngSeed+100);
S4=summarize_groups(D,D.GeoCluster4,string(compose('Geo cluster %d',(1:4)')), ...
    "Cluster4",minCores,minPerCampaign,minSupportedCampaigns,nBoot,rngSeed+200);
S=[S1;S3;S4];

% Full region/cluster by campaign tables expose campaign domination.
C=[campaign_breakdown(D,D.PhysicalRegion,"Physical"); ...
   campaign_breakdown(D,D.GeoCluster3,"Cluster3"); ...
   campaign_breakdown(D,D.GeoCluster4,"Cluster4")];

% Within-campaign centering is DESCRIPTIVE, not controlled causal inference.
D.CampaignCenteredResidual_kgm3=nan(height(D),1);
uc=unique(D.Campaign,'stable');
for i=1:numel(uc)
    z=D.Campaign==uc(i);
    D.CampaignCenteredResidual_kgm3(z)= ...
        D.Residual_kgm3(z)-mean(D.Residual_kgm3(z));
end
W=[within_campaign(D,D.PhysicalRegion,"Physical"); ...
   within_campaign(D,D.GeoCluster3,"Cluster3"); ...
   within_campaign(D,D.GeoCluster4,"Cluster4")];

% Explicitly show if any campaign spans the geographic group boundaries.
coverage=table();
for i=1:numel(uc)
    z=D.Campaign==uc(i);
    coverage=[coverage;table(uc(i),nnz(z), ...
       numel(unique(D.PhysicalRegion(z))), ...
       numel(unique(D.GeoCluster3(z))), ...
       numel(unique(D.GeoCluster4(z))), ...
       'VariableNames',{'Campaign','N','NPhysicalRegions', ...
                        'NGeoClusters3','NGeoClusters4'})]; %#ok<AGROW>
end

% Cross-tab between physical regions and coordinate-only clusters.
T=table();
for i=1:numel(regions)
    z=D.PhysicalRegion==regions(i);
    for k=1:3
        T=[T;table(regions(i),"Geo cluster "+k, ...
            nnz(z & D.GeoCluster3=="Geo cluster "+k), ...
            'VariableNames',{'PhysicalRegion','GeoCluster3','N'})]; %#ok<AGROW>
    end
end

% Never overwrite prior R32 output. New timestamped diagnostic subfolder.
runStamp=datestr(now,'yyyymmdd_HHMMSS_FFF');
outDir=fullfile(revisionDir,'results','R32_geographic_residual_refined',runStamp);
figDir=fullfile(revisionDir,'figures');
if ~isfolder(outDir), mkdir(outDir); end
if ~isfolder(figDir), mkdir(figDir); end
writetable(D,fullfile(outDir,'core_residuals_and_groups.csv'));
writetable(S,fullfile(outDir,'regional_and_cluster_summary.csv'));
writetable(C,fullfile(outDir,'group_campaign_breakdown.csv'));
writetable(W,fullfile(outDir,'within_campaign_centered.csv'));
writetable(coverage,fullfile(outDir,'campaign_geographic_overlap.csv'));
writetable(T,fullfile(outDir,'physical_vs_cluster_crosstab.csv'));

figureFile = ''; % No response figure required.
% Publication response uses no figure from this diagnostic.
% Set to true only for optional exploratory plotting.
makeExtraPlot = false;
if makeExtraPlot
% Diagnostic plot: real geographical positions (not projected basin map).
f=figure('Visible','off','Color','w','Position',[100 100 1300 860]);
tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');

ax=nexttile(tl,1);
scatter(ax,lon,lat,34,D.Residual_kgm3,'filled');
colormap(ax,parula(256)); colorbar(ax); caxis(ax,[-20,20]);
xlabel(ax,'Longitude (degrees E)'); ylabel(ax,'Latitude (degrees N)');
title(ax,'Original R01 LOCO residuals (kg m^{-3})');
xlim(ax,[-180,180]); ylim(ax,[min([70;lat])-1,90]); grid(ax,'on');

ax=nexttile(tl,2);
regionID=zeros(height(D),1);
for i=1:numel(regions), regionID(D.PhysicalRegion==regions(i))=i; end
scatter(ax,lon,lat,32,regionID,'filled');
colormap(ax,lines(numel(regions))); caxis(ax,[.5,numel(regions)+.5]);
cb=colorbar(ax); cb.Ticks=1:numel(regions); cb.TickLabels=cellstr(regions);
xlabel(ax,'Longitude (degrees E)'); ylabel(ax,'Latitude (degrees N)');
title(ax,'A: predeclared physical regions');
xlim(ax,[-180,180]); ylim(ax,[min([70;lat])-1,90]); grid(ax,'on');

ax=nexttile(tl,3);
clusterID=str2double(erase(D.GeoCluster3,'Geo cluster '));
scatter(ax,lon,lat,32,clusterID,'filled');
colormap(ax,lines(3)); caxis(ax,[.5,3.5]);
cb=colorbar(ax); cb.Ticks=1:3; cb.TickLabels={'Cluster 1','Cluster 2','Cluster 3'};
xlabel(ax,'Longitude (degrees E)'); ylabel(ax,'Latitude (degrees N)');
title(ax,'B: coordinates-only spherical clustering (K=3)');
xlim(ax,[-180,180]); ylim(ax,[min([70;lat])-1,90]); grid(ax,'on');

ax=nexttile(tl,4);
X=S(S.Scheme=="Physical",:);
bar(ax,1:height(X),X.MeanBias_kgm3); hold(ax,'on');
for i=1:height(X)
    if isfinite(X.ClusterCI_Low(i))
        plot(ax,[i,i],[X.ClusterCI_Low(i),X.ClusterCI_High(i)], ...
            'k-','LineWidth',2);
    end
end
yline(ax,0,'k:'); grid(ax,'on');
xticks(ax,1:height(X)); xticklabels(ax,cellstr(X.Group)); xtickangle(ax,23);
ylabel(ax,'Predicted minus observed (kg m^{-3})');
title(ax,'Regional bias; campaign-cluster CI where estimable');
hold(ax,'off');
figureFile=fullfile(figDir,['R32_geographic_residual_refined_' runStamp '.png']);
exportgraphics(f,figureFile,'Resolution',220); close(f);
end

fprintf('\nR32 REFINED GEOGRAPHIC RESIDUAL DIAGNOSTIC\n');
fprintf('%d geolocated Arctic Ocean cores, %d campaigns. No refitting.\n', ...
    height(D),numel(uc));
fprintf('Regions are fixed by geography, NOT selected from residuals.\n');
fprintf('Bias is predicted minus observed density (kg m^-3).\n');
fprintf('\nPHYSICAL REGIONS:\n'); disp(S1);
fprintf('\nCOORDINATE-ONLY CLUSTERS (K=3):\n'); disp(S3);
fprintf('\nCOORDINATE-ONLY CLUSTERS (K=4):\n'); disp(S4);
fprintf('\nCAMPAIGN OVERLAP:\n'); disp(coverage);
fprintf('\nCAMPAIGN-CENTERED MEANS (descriptive):\n'); disp(W);
fprintf('\nOutputs: %s\n',outDir);
fprintf(['CAUTION: region, season, ice age, and campaign remain confounded; ' ...
    'one-campaign groups do not establish regional effects.\n']);
R=struct('summary',S,'breakdown',C,'coverage',coverage, ...
    'withinCampaign',W,'crossTab',T,'resultsDir',outDir,'figure',figureFile);
end

function reg=geographic_regions(lat,lon)
% Approximate descriptive sampling regions, not formal bathymetric masks.
% Priority avoids overlaps. "Other" makes assignment exhaustive.
% Central Arctic: latitude >=85N, all longitudes.
% Eurasian Basin: 80-85N, longitude 0-120E.
% Fram/Greenland gateway: below 85N, longitude -30 to 20E.
% Barents/Svalbard sector: below 80N, longitude 20 to 70E.
% Anything else explicitly reported as other/unclassified.
n=numel(lat);
reg=repmat("Other Arctic / unclassified",n,1);
m=lat>=85;
reg(m)="Central Arctic (>=85N)";
m=lat>=80 & lat<85 & lon>=0 & lon<120;
reg(m)="Eurasian Basin (80-85N)";
m=lat<85 & lon>=-30 & lon<20 & ...
    reg=="Other Arctic / unclassified";
reg(m)="Fram/Greenland gateway";
m=lat<80 & lon>=20 & lon<70 & ...
    reg=="Other Arctic / unclassified";
reg(m)="Barents/Svalbard sector";
end

function c=normalize_campaign(raw)
c=strtrim(string(raw));
% Do not split FYI/SYI from same field campaign into independent folds.
for prefix=["MOSAiC","CONTRASTS","GoNorth","Nansen Legacy"]
    c(startsWith(c,prefix,'IgnoreCase',true))=prefix;
end
end

function idx=spherical_clusters(X,k)
% Deterministic spherical k-means; does NOT use Statistics Toolbox.
% Uses geography only. Multiple starts protect against unlucky seeding.
X=X./max(sqrt(sum(X.^2,2)),eps);
n=size(X,1);
assert(k<=n,'More geographic clusters than data.');
best=inf; idx=ones(n,1);
for start=1:8
    % Farthest-first centers; starting core rotates deterministically.
    first=1+mod(floor((start-.5)*n/8),n);
    centers=zeros(k,3); centers(1,:)=X(first,:);
    nearest=2*(1-X*centers(1,:)');
    for j=2:k
        [~,far]=max(nearest);
        centers(j,:)=X(far,:);
        nearest=min(nearest,2*(1-X*centers(j,:)'));
    end
    labels=zeros(n,1);
    for iter=1:100
        dist=2*(1-X*centers');
        [~,newLabels]=min(dist,[],2);
        if isequal(labels,newLabels),break;end
        labels=newLabels;
        for j=1:k
            z=labels==j;
            if any(z)
                v=mean(X(z,:),1); normv=sqrt(sum(v.^2));
                if normv>0,centers(j,:)=v/normv;end
            else
                [~,far]=max(min(dist,[],2));
                centers(j,:)=X(far,:);
            end
        end
    end
    if numel(unique(labels))<k,continue;end
    dist=2*(1-X*centers');
    objective=sum(dist(sub2ind(size(dist),(1:n)',labels)));
    if objective<best
        best=objective;idx=labels;
    end
end
% Order cluster IDs by latitude of center, then longitude for stability.
centerLat=zeros(k,1); centerLon=zeros(k,1);
for j=1:k
    v=mean(X(idx==j,:),1); v=v/max(sqrt(sum(v.^2)),eps);
    centerLat(j)=asind(v(3)); centerLon(j)=atan2d(v(2),v(1));
end
[~,order]=sortrows([-centerLat,centerLon],[1,2]);
renumber=zeros(k,1); renumber(order)=(1:k)';
idx=renumber(idx);
end

function S=summarize_groups(D,groups,names,scheme,minCores, ...
                                      minPerCampaign,minSupported,nBoot,seed)
groups=string(groups); names=string(names); scheme=string(scheme);
S=table(); camps=string(D.Campaign);
for i=1:numel(names)
    label=string(names(i)); z=groups==label;
    residual=D.Residual_kgm3(z); n=numel(residual);
    uc=unique(camps(z)); count=zeros(numel(uc),1);
    avg=nan(numel(uc),1);
    for j=1:numel(uc)
        zz=z & camps==uc(j);
        count(j)=nnz(zz); avg(j)=mean(D.Residual_kgm3(zz));
    end
    support=nnz(count>=minPerCampaign);
    adequate=(n>=minCores && support>=minSupported);
    if n==0
        bias=NaN; error=NaN; meanLat=NaN; lonMean=NaN;
        nFYI=0; nCold=0;
    else
        bias=mean(residual); error=sqrt(mean(residual.^2));
        meanLat=mean(D.Lat(z));
        % Circular longitude mean, valid at the +/-180-degree seam.
        lonMean=atan2d(mean(sind(D.Lon180(z))),mean(cosd(D.Lon180(z))));
        nFYI=nnz(string(D.IceAgeGroup(z))=="FYI");
        nCold=nnz(D.Temperature_C(z)<=-2.5);
    end
    ciLow=NaN;ciHigh=NaN;
    if adequate && numel(uc)>=3
        oldRng=rng; rng(seed+i,'twister');
        boot=zeros(nBoot,1);
        for b=1:nBoot
            s=randi(numel(uc),numel(uc),1);
            boot(b)=sum(count(s).*avg(s))/sum(count(s));
        end
        rng(oldRng);
        q=prctile(boot,[2.5,97.5]); ciLow=q(1);ciHigh=q(2);
    end
    status="Exploratory: sparse / campaign-dominated";
    if adequate
        status="Descriptive: multicampaign coverage";
    end
    S=[S;table(scheme,label,n,numel(uc),support,bias,error, ...
        ciLow,ciHigh,meanLat,lonMean,nFYI,nCold,status, ...
        'VariableNames',{'Scheme','Group','N','NCampaigns', ...
        'NCampaignsWithAtLeast3Cores','MeanBias_kgm3','RMSE_kgm3', ...
        'ClusterCI_Low','ClusterCI_High','MeanLatitude','CircularMeanLongitude', ...
        'NFYI','NCold','CoverageStatus'})]; %#ok<AGROW>
end
end

function C=campaign_breakdown(D,groups,scheme)
groups=string(groups); scheme=string(scheme);
C=table(); g=unique(groups,'stable');
for i=1:numel(g)
    z=groups==g(i);
    uc=unique(D.Campaign(z),'stable');
    for j=1:numel(uc)
        zz=z & D.Campaign==uc(j);
        C=[C;table(scheme,g(i),uc(j),nnz(zz), ...
            mean(D.Residual_kgm3(zz)), ...
            'VariableNames',{'Scheme','Group','Campaign','N','MeanBias_kgm3'})]; %#ok<AGROW>
    end
end
end

function W=within_campaign(D,groups,scheme)
groups=string(groups); scheme=string(scheme);
W=table(); g=unique(groups,'stable');
for i=1:numel(g)
    z=groups==g(i);
    W=[W;table(scheme,g(i),nnz(z), ...
        mean(D.CampaignCenteredResidual_kgm3(z)), ...
        'VariableNames',{'Scheme','Group','N', ...
        'CampaignCenteredBias_kgm3'})]; %#ok<AGROW>
end
end
