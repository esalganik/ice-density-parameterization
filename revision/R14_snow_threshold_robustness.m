function R14_snow_threshold_robustness
% R14 - Robustness of the rounded snow threshold at local and satellite scales.
% Run from script/revision. Requires the existing R07 Q and R02 P MAT files.
% No NetCDF reads, coefficient updates or operational retrieval changes.
% The lower snow threshold is zero; the rounded density branches are fixed.
% Diagnostic FB uses the observed density (reconstruction). Satellite FB
% does not use it, but a regional predictor is compared with local density.
% LOCO is conditional on the fixed branches. Bootstrap is descriptive:
% entire campaigns are sampled, with only 5-6 independent campaign blocks.
% Physically inferred snow thresholds preserve the snow weighting, NOT the
% hydrostatic snow load or radar propagation correction.
root=fileparts(mfilename('fullpath'));
dat=fullfile(root,'data'); res=fullfile(root,'results'); fig=fullfile(root,'figures');
if ~isfolder(res), mkdir(res); end
if ~isfolder(fig), mkdir(fig); end
S=load(fullfile(dat,'R07_colocated_predictor_offsets.mat'),'Q'); Q=S.Q;
S=load(fullfile(dat,'R02_snow_model_validation.mat'),'P'); P=S.P;
assert(numel(unique(Q.InputRow))==height(Q),'Duplicate R07 rows');
L=P(P.Model=="DiagnosticFreeboard" & P.SnowProduct=="Measured",:);
H=P(P.Model=="DiagnosticFreeboard" & P.SnowProduct=="MERRA2",:);
assert(numel(unique(L.InputRow))==height(L) && numel(unique(H.InputRow))==height(H),'Duplicate R02 rows');
[ok,j]=ismember(Q.InputRow,L.InputRow); assert(all(ok),'Missing local R02 rows');
[ok,k]=ismember(Q.InputRow,H.InputRow); assert(all(ok),'Missing hybrid R02 rows');
assert(isequaln(Q.MeasuredSnow_m,L.InputSnow_m(j)) && isequaln(Q.CoreGridSnow_m,H.InputSnow_m(k)),'R02 and R07 snow inputs differ');
assert(isequaln(Q.RawDiagnosticFreeboard_m,L.RawDiagnosticFreeboard_m(j)) && isequaln(Q.HybridRawFB_m,H.RawDiagnosticFreeboard_m(k)),'R02 and R07 freeboards differ');
assert(isequaln(Q.Observed_kgm3,L.Observed_kgm3(j)),'R02 and R07 density mismatch');
% One common full sample for local and hybrid; one common matched sample
% for local, hybrid and satellite. No silent changes of support with H.
full=isfinite(Q.MeasuredSnow_m)&Q.MeasuredSnow_m>=0 & ...
 isfinite(Q.CoreGridSnow_m)&Q.CoreGridSnow_m>=0 & ...
 isfinite(Q.RawDiagnosticFreeboard_m)&isfinite(Q.HybridRawFB_m)& ...
 isfinite(Q.Observed_kgm3)&isfinite(Q.Temperature_C)& ...
 ~ismissing(string(Q.CampaignGroup))&~ismissing(string(Q.Season));
matched=full & Q.Valid & isfinite(Q.SatSnow_m)&Q.SatSnow_m>=0 & ...
 isfinite(Q.SatFB_m)&isfinite(Q.CellTimeGroup);
assert(any(full)&&any(matched),'Empty analysis sample');
fprintf('R14: %d full / %d common matched cores; %d cell intervals.\n',nnz(full),nnz(matched),numel(unique(Q.CellTimeGroup(matched))));
% 1--25 cm grid (0.1 cm step); fixed benchmarks 5 and 9 cm included.
Hcm=1:0.1:25; Hm=Hcm/100; [~,i5]=min(abs(Hcm-5)); [~,i9]=min(abs(Hcm-9));
nb=2000; rng(14,'twister');
cohorts=["Local full","Hybrid full","Local matched","Hybrid matched","Satellite matched"];
refs=[5 9 5 9 9];
mask={full,full,matched,matched,matched};
FB={Q.RawDiagnosticFreeboard_m,Q.HybridRawFB_m,Q.RawDiagnosticFreeboard_m,Q.HybridRawFB_m,Q.SatFB_m};
SN={Q.MeasuredSnow_m,Q.CoreGridSnow_m,Q.MeasuredSnow_m,Q.CoreGridSnow_m,Q.SatSnow_m};
% These are fixed evaluation strata, not changing as the tested H changes.
% Snow classes: [0,1], (1,5), [5,9), [9,20), >=20 cm, separately per predictor.
% Equal snow-class weight is a sensitivity test, not a population weighting.
wnames=["Core","Campaign","Cell interval","Season","Thermal","Snow class"];
Curves=table(); Opt=table(); Folds=table(); CV=table(); CoreCV=table(); Boot=table(); Snow=table(); SnowBoot=table();
for c=1:numel(cohorts)
 q=mask{c}; T=Q(q,:); x=FB{c}(q); s=SN{c}(q); y=T.Observed_kgm3;
 n=height(T); ref=refs(c); [~,iref]=min(abs(Hcm-ref));
 % MATLAB implicit expansion: n cores x n thresholds.
 Y=predict(x,s,Hm); E=Y-y; E2=E.^2;
 if c==1 || c==3, old=T.Local5; elseif c==2 || c==4, old=T.Hybrid9; else, old=T.Satellite9; end
 assert(all(abs(Y(:,iref)-old)<1e-8),'Rounded model does not reproduce R07');
 camp=string(T.CampaignGroup); season=string(T.Season); cold=T.Temperature_C< -2.5;
 [G,~,ic]=unique(camp); ng=numel(G); assert(ng>=2,'Need at least two campaigns');
 thermal=repmat("Warmer",n,1); thermal(cold)="Cold";
 cls=ones(n,1); cls(s>.01)=2; cls(s>=.05)=3; cls(s>=.09)=4; cls(s>=.20)=5;
 keys={ones(n,1),camp,T.CellTimeGroup,season,thermal,cls};
 avail=true(1,numel(wnames)); if c<=2, avail(3)=false; end
 % Campaign block bootstrap: use the same random draws for all weightings
 % within this cohort. Draw campaign multiplicities, not individual cores.
 % Predefined full-cohort base weights are multiplied by block multiplicity.
 draws=randi(ng,ng,nb); counts=zeros(ng,nb);
 for b=1:nb, counts(:,b)=accumarray(draws(:,b),1,[ng 1]); end
 mult=counts(ic,:);
 for v=find(avail)
  w=groupweights(keys{v});
  loss=w'*E2; rms=sqrt(loss);
  [i,flatMin,flatMax]=choose(loss,Hcm,ref);
  near01=Hcm(rms<=rms(i)+.1+1e-12); near02=Hcm(rms<=rms(i)+.2+1e-12);
  % Range is the envelope of near-minimum grid points, not a CI.
  W=w.*mult; W=W./sum(W,1); bl=W'*E2;
  bh=nan(nb,1); bf=false(nb,1); blo=bh; bhi=bh;
  for b=1:nb
   [ib,blo(b),bhi(b)]=choose(bl(b,:),Hcm,ref); bh(b)=Hcm(ib); bf(b)=bhi(b)-blo(b)>1e-8;
  end
  p=quant(bh,[.025 .5 .975]);
  d95=quant(sqrt(bl(:,i9))-sqrt(bl(:,i5)),[.025 .5 .975]);
  Opt=[Opt;table(cohorts(c),wnames(v),n,ng,Hcm(i),rms(i),rms(i5),rms(i9), ...
   flatMin,flatMax,min(near01),max(near01),numel(near01),min(near02),max(near02),numel(near02), ...
   p(1),p(2),p(3),100*mean(bf),100*mean(bh==Hcm(1)|bh==Hcm(end)),d95(1),d95(2),d95(3), ...
   'VariableNames',{'Cohort','Weighting','N','NCampaigns','Optimum_cm','MinRMSE','RMSE5','RMSE9', ...
   'TiedMin_cm','TiedMax_cm','Within01Min_cm','Within01Max_cm','Within01NGrid', ...
   'Within02Min_cm','Within02Max_cm','Within02NGrid','BootP025_cm','BootMedian_cm','BootP975_cm','BootstrapTies_pct','BootstrapBoundary_pct','BootDeltaRMSE9minus5_P025','BootDeltaRMSE9minus5_Median','BootDeltaRMSE9minus5_P975'})]; %#ok<AGROW>
  Boot=[Boot;table(repmat(cohorts(c),nb,1),repmat(wnames(v),nb,1),(1:nb)',bh,blo,bhi, ...
   'VariableNames',{'Cohort','Weighting','Replicate','Optimum_cm','TiedMin_cm','TiedMax_cm'})]; %#ok<AGROW>
  Curves=[Curves;curveRows(cohorts(c),wnames(v),"All",Hcm,Y,y,w)]; %#ok<AGROW>
  % Honest threshold tuning: select H on training campaigns only, then
  % evaluate those predictions on the withheld campaign. Fixed 5/9 cm
  % comparators on the same cores are not independently trained models.
  held=nan(n,1); selected=held;
  for g=1:ng
   test=ic==g; train=~test; wt=groupweights(keys{v}(train));
   lt=wt'*E2(train,:); [it,tlo,thi]=choose(lt,Hcm,ref);
   held(test)=Y(test,it); selected(test)=Hcm(it);
   Folds=[Folds;table(cohorts(c),wnames(v),G(g),nnz(train),nnz(test),Hcm(it),tlo,thi,sqrt(lt(it)), ...
    'VariableNames',{'Cohort','Weighting','HeldOut','NTrain','NTest','Selected_cm','TiedMin_cm','TiedMax_cm','TrainingRMSE'})]; %#ok<AGROW>
  end
  assert(all(isfinite(held)),'Incomplete LOCO predictions');
  CoreCV=[CoreCV;table(T.InputRow,camp,repmat(cohorts(c),n,1),repmat(wnames(v),n,1),selected,y,held,Y(:,i5),Y(:,i9), ...
   'VariableNames',{'InputRow','Campaign','Cohort','Weighting','Selected_cm','Observed','LOCO','Fixed5','Fixed9'})]; %#ok<AGROW>
  gs={true(n,1),cold,~cold,cold & s<.09,~cold & s<.09};
  labs=["All","Cold","Warmer","Cold predictor <9 cm","Warmer predictor <9 cm"];
  for a=1:numel(gs)
   z=gs{a}; if ~any(z),continue;end
   % Same weighting definition on each fixed evaluation subset.
   ww=groupweights(keys{v}(z)); pp=[held(z),Y(z,i5),Y(z,i9)]; yy=y(z); er=pp-yy;
   ev=["LOCO selected","Fixed 5","Fixed 9"];
   for e=1:3
    ee=er(:,e); pr=pp(:,e);
    CV=[CV;table(cohorts(c),wnames(v),labs(a),ev(e),nnz(z),sum(ww.*ee),sqrt(sum(ww.*ee.^2)),sum(ww.*abs(ee)), ...
     100*sum(ww.*(pr<890 & yy>=890)), ...
     'VariableNames',{'Cohort','Weighting','Group','Evaluation','N','Bias','RMSE','MAE','FalseLow_pct'})]; %#ok<AGROW>
   end
  end
 end
 % Descriptive curves for fixed thermal, season and low-snow groups.
 labels=["Cold","Warmer","DJF","MAM","JJA","SON","Cold predictor <9 cm","Warmer predictor <9 cm"];
 gs={cold,~cold,season=="DJF",season=="MAM",season=="JJA",season=="SON",cold&s<.09,~cold&s<.09};
 for a=1:numel(gs)
  z=gs{a}; if ~any(z),continue;end
  Curves=[Curves;curveRows(cohorts(c),"Core",labels(a),Hcm,Y(z,:),y(z),ones(nnz(z),1)/nnz(z))]; %#ok<AGROW>
 end
 fprintf('%s: %d cores, %d campaigns.\n',cohorts(c),n,ng);
end
%% Snow-equivalent thresholds, based on paired snow only (no density fit).
% Fit measured snow = alpha * model snow, through origin, for local >1 cm.
% Also calculate ratio of means; these estimators answer different questions.
% Derive H_equiv = 5 cm / alpha. The ratio is not valid at zero snow;
% local zero observations are summarized separately, including summer.
products=["Core-grid full","Core-grid matched","CS2-grid matched"];
for c=1:3
 if c==1, q=full; x=Q.CoreGridSnow_m; elseif c==2, q=matched; x=Q.CoreGridSnow_m; else, q=matched; x=Q.SatSnow_m; end
 y=Q.MeasuredSnow_m; season=string(Q.Season); cold=Q.Temperature_C< -2.5;
 groups=["All snow-covered","Cold snow-covered","Warmer snow-covered","DJF snow-covered","MAM snow-covered","JJA snow-covered","SON snow-covered","Local zero","JJA local zero","SON local zero"];
 pos=y>.01; zero=abs(y)<=1e-8;
 gs={pos,pos&cold,pos&~cold,pos&season=="DJF",pos&season=="MAM",pos&season=="JJA",pos&season=="SON",zero,zero&season=="JJA",zero&season=="SON"};
 for a=1:numel(gs)
  z=q&gs{a}; if ~any(z),continue;end
  xx=x(z); yy=y(z); n=nnz(z); [G,~,ic]=unique(string(Q.CampaignGroup(z))); ng=numel(G);
  w=ones(n,1)/n; [alpha,ratio]=snowfit(xx,yy,w); eq=NaN; er=NaN;
  if a<=7 && isfinite(alpha)&&alpha>0,eq=5/alpha;end
  if a<=7 && isfinite(ratio)&&ratio>0,er=5/ratio;end
  % Bootstrap only for snow-covered groups with at least two campaigns.
  bval=nan(nb,2);
  if a<=7 && ng>=2
   for b=1:nb
    count=accumarray(randi(ng,ng,1),1,[ng 1]); wb=count(ic); wb=wb/sum(wb);
    [ab,rb]=snowfit(xx,yy,wb);
    if isfinite(ab)&&ab>0,bval(b,1)=5/ab;end
    if isfinite(rb)&&rb>0,bval(b,2)=5/rb;end
   end
   SnowBoot=[SnowBoot;table(repmat(products(c),nb,1),repmat(groups(a),nb,1),(1:nb)',bval(:,1),bval(:,2), ...
    'VariableNames',{'Product','Group','Replicate','EquivalentLS_cm','EquivalentRatio_cm'})]; %#ok<AGROW>
  end
  p=quant(bval(:,1),[.025 .5 .975]); r=quant(bval(:,2),[.025 .5 .975]);
  % Leave-one-campaign-out snow scaling: evaluate on covered observations.
  % If training snow is degenerate, keep missing rather than invent alpha.
  cv=nan(n,1);
  if a<=7 && ng>=2
   for g=1:ng
    test=ic==g; train=~test; [aa,~]=snowfit(xx(train),yy(train),ones(nnz(train),1)/nnz(train));
    if isfinite(aa)&&aa>0,cv(test)=aa*xx(test);end
   end
  end
  cvRMSE=NaN; if all(isfinite(cv)),cvRMSE=100*sqrt(mean((cv-yy).^2));end
  if a>7, alpha=NaN; ratio=NaN; end
  Snow=[Snow;table(products(c),groups(a),n,ng,100*mean(yy),100*mean(xx),100*mean(xx-yy), ...
   100*sqrt(mean((xx-yy).^2)),100*sqrt(mean(((5/9)*xx-yy).^2)),alpha,ratio,eq,er, ...
   p(1),p(2),p(3),r(1),r(2),r(3),nnz(isfinite(bval(:,1))),cvRMSE,100*mean(xx>.01),100*mean(xx>=.05),100*mean(xx>=.09), ...
   'VariableNames',{'Product','Group','N','NCampaigns','LocalMean_cm','ModelMean_cm','Offset_cm','RawRMSE_cm','Scaled5over9RMSE_cm', ...
   'AlphaLS','AlphaRatio','EquivalentLS_cm','EquivalentRatio_cm','LSBoot025_cm','LSBootMedian_cm','LSBoot975_cm', ...
   'RatioBoot025_cm','RatioBootMedian_cm','RatioBoot975_cm','NValidBootstrap','LOCOScaledRMSE_cm','ModelAbove1_pct','ModelAtLeast5_pct','ModelAtLeast9_pct'})]; %#ok<AGROW>
 end
end
%% Descriptive subgroup minima (not separately recommended coefficients).
GroupOpt=table();
for c=1:numel(cohorts)
 labs=unique(Curves.Group(Curves.Cohort==cohorts(c)&Curves.Weighting=="Core"));
 for a=1:numel(labs)
  z=Curves(Curves.Cohort==cohorts(c)&Curves.Weighting=="Core"&Curves.Group==labs(a),:);
  [i,lo,hi]=choose(z.RMSE.^2,z.Threshold_cm,refs(c));
  near=z.Threshold_cm(z.RMSE<=z.RMSE(i)+.2+1e-12);
  GroupOpt=[GroupOpt;table(cohorts(c),labs(a),z.N(1),z.Threshold_cm(i),z.RMSE(i),z.RMSE(i5),z.RMSE(i9),lo,hi,min(near),max(near), ...
   'VariableNames',{'Cohort','Group','N','Optimum_cm','MinRMSE','RMSE5','RMSE9','TiedMin_cm','TiedMax_cm','Within02Min_cm','Within02Max_cm'})]; %#ok<AGROW>
 end
end
%% Print and save all diagnostics. No PDF output.
writetable(Curves,fullfile(res,'R14_threshold_curves.csv'));
writetable(Opt,fullfile(res,'R14_threshold_optima.csv'));
writetable(GroupOpt,fullfile(res,'R14_group_threshold_optima.csv'));
writetable(Folds,fullfile(res,'R14_threshold_folds.csv'));
writetable(CV,fullfile(res,'R14_threshold_LOCO_metrics.csv'));
writetable(CoreCV,fullfile(res,'R14_threshold_LOCO_predictions.csv'));
writetable(Boot,fullfile(res,'R14_threshold_bootstrap.csv'));
writetable(Snow,fullfile(res,'R14_snow_equivalent_thresholds.csv'));
writetable(SnowBoot,fullfile(res,'R14_snow_equivalent_bootstrap.csv'));
save(fullfile(dat,'R14_snow_threshold_robustness.mat'),'Curves','Opt','GroupOpt','Folds','CV','CoreCV','Boot','Snow','SnowBoot','Hcm','nb','cohorts','refs','wnames');
fprintf('\nOptimal thresholds and near-minimum range (rounded equation):\n');
disp(Opt(:,{'Cohort','Weighting','Optimum_cm','MinRMSE','RMSE5','RMSE9','Within02Min_cm','Within02Max_cm','BootP025_cm','BootP975_cm'}));
fprintf('\nSatellite subgroup minima (descriptive, not separately calibrated models):\n');
disp(GroupOpt(GroupOpt.Cohort=="Satellite matched",:));
fprintf('\nSatellite: core-weighted fixed benchmarks vs LOCO-selected thresholds:\n');
disp(CV(CV.Cohort=="Satellite matched" & CV.Weighting=="Core",:));
fprintf('\nSnow-equivalent thresholds (local snow >1 cm):\n');
disp(Snow(Snow.Group=="All snow-covered",{'Product','N','AlphaLS','AlphaRatio','EquivalentLS_cm','EquivalentRatio_cm','LSBoot025_cm','LSBoot975_cm','RawRMSE_cm','Scaled5over9RMSE_cm','LOCOScaledRMSE_cm'}));
fprintf('\nSnow-free observations (not used to infer alpha):\n');
disp(Snow(Snow.Group=="Local zero"|Snow.Group=="JJA local zero",{'Product','Group','N','ModelMean_cm','ModelAbove1_pct','ModelAtLeast5_pct','ModelAtLeast9_pct'}));
%% Figure: explicit normalized axes, readable 2 x 2 layout and PNG only.
% Publication response uses no figure from this diagnostic.
% Set to true only for optional exploratory plotting.
makeExtraPlot = false;
if makeExtraPlot
f=figure('Color','w','Units','centimeters','Position',[2 2 22 18]);
positions=[.135 .59 .335 .33;.64 .59 .335 .33;.135 .105 .335 .33;.64 .105 .335 .33];
ax=gobjects(4,1);for a=1:4,ax(a)=axes(f,'Position',positions(a,:));hold(ax(a),'on');end
cl=[.30 .30 .30]; ch=[.80 .47 .15]; cs=[.18 .43 .68]; cw=[.82 .35 .16];
% (a) full and matched curves; solid matched, dashed full.
colors=[cl;ch;cl;ch;cs]; styles={'--','--','-','-','-'}; hh=gobjects(5,1);
for c=1:5
 z=Curves.Cohort==cohorts(c)&Curves.Weighting=="Core"&Curves.Group=="All";
 hh(c)=plot(ax(1),Curves.Threshold_cm(z),Curves.RMSE(z),styles{c},'Color',colors(c,:),'LineWidth',1.6);
end
xline(ax(1),5,':','Color',[.55 .55 .55]);xline(ax(1),9,':','Color',[.55 .55 .55]);
xlabel(ax(1),'Snow threshold (cm)');ylabel(ax(1),'Density RMSE (kg m^{-3})');
title(ax(1),'(a) Predictor comparison','FontWeight','normal','HorizontalAlignment','left');
legend(ax(1),hh,cellstr(cohorts),'Location','best','FontSize',8,'Box','off');
% (b) satellite thermal sensitivity; cold low-snow is a fixed 9 cm subset.
labels=["All","Cold","Warmer","Cold predictor <9 cm"]; colors=[cl;cs;cw;.55 .36 .67]; hh=gobjects(4,1);
for a=1:4
 z=Curves.Cohort=="Satellite matched"&Curves.Weighting=="Core"&Curves.Group==labels(a);
 hh(a)=plot(ax(2),Curves.Threshold_cm(z),Curves.RMSE(z),'Color',colors(a,:),'LineWidth',1.6);
end
xline(ax(2),5,':','Color',[.55 .55 .55]);xline(ax(2),9,':','Color',[.55 .55 .55]);
xlabel(ax(2),'Snow threshold (cm)');ylabel(ax(2),'Density RMSE (kg m^{-3})');
title(ax(2),'(b) Satellite: thermal regimes','FontWeight','normal');
legend(ax(2),hh,{'All','Cold','Warmer','Cold, snow <9 cm'},'Location','best','FontSize',8,'Box','off');
for a=1:2,xlim(ax(a),[1 25]);xticks(ax(a),[1 5 9 15 20 25]);end
% (c) Optimum and bootstrap interval, compare on identical matched subset.
% Intervals are campaign bootstrap percentiles; point is bootstrap median.
hh=gobjects(2,1); names=["Hybrid matched","Satellite matched"];
for a=1:2
 col=ch; if a==2,col=cs;end
 z=Opt(Opt.Cohort==names(a),:); [tf,j]=ismember(wnames,z.Weighting); idx=find(tf); zz=z(j(tf),:);
 yy=idx(:)+(a-1.5)*.24; mid=zz.BootMedian_cm;
 hh(a)=errorbar(ax(3),mid,yy,mid-zz.BootP025_cm,zz.BootP975_cm-mid,'horizontal','o','Color',col,'MarkerFaceColor',col,'MarkerSize',4,'LineWidth',1.2,'CapSize',4,'LineStyle','none');
 plot(ax(3),zz.Optimum_cm,yy,'x','Color',col,'MarkerSize',5,'LineWidth',1.0,'HandleVisibility','off');
end
xline(ax(3),5,':','Color',[.55 .55 .55]);xline(ax(3),9,':','Color',[.55 .55 .55]);
ylim(ax(3),[.5 6.5]);yticks(ax(3),1:6);yticklabels(ax(3),{'Core','Campaign','Cell interval','Season','Thermal','Snow class'});set(ax(3),'YDir','reverse');
xlim(ax(3),[1 25]);xticks(ax(3),[1 5 9 15 20 25]);xlabel(ax(3),'Optimal threshold (cm)');title(ax(3),'(c) Weighting and uncertainty','FontWeight','normal');
legend(ax(3),hh,{'Hybrid','Satellite'},'Location','best','FontSize',8,'Box','off');
% (d) snow-only equivalent H, snow-covered observations. Plot both slope
% and ratio estimators with bootstrap median and interval; x = point fit.
z=Snow(Snow.Group=="All snow-covered",:); hh=gobjects(2,1);
for a=1:2
 if a==1, mid=z.LSBootMedian_cm; lo=z.LSBoot025_cm; hi=z.LSBoot975_cm; point=z.EquivalentLS_cm; col=cs;
 else, mid=z.RatioBootMedian_cm; lo=z.RatioBoot025_cm; hi=z.RatioBoot975_cm; point=z.EquivalentRatio_cm; col=ch;end
 yy=(1:height(z))'+(a-1.5)*.24;
 hh(a)=errorbar(ax(4),mid,yy,mid-lo,hi-mid,'horizontal','o','Color',col,'MarkerFaceColor',col,'MarkerSize',4,'LineWidth',1.2,'CapSize',4,'LineStyle','none');
 plot(ax(4),point,yy,'x','Color',col,'MarkerSize',5,'LineWidth',1,'HandleVisibility','off');
end
xline(ax(4),5,':','Color',[.55 .55 .55]);xline(ax(4),9,':','Color',[.55 .55 .55]);
ylim(ax(4),[.5 3.5]);yticks(ax(4),1:3);yticklabels(ax(4),{'Core-grid all','Core-grid matched','CS2-grid matched'});set(ax(4),'YDir','reverse');
xlabel(ax(4),'Snow-equivalent threshold (cm)');title(ax(4),'(d) Snow scaling only','FontWeight','normal');
legend(ax(4),hh,{'Origin fit','Ratio of means'},'Location','best','FontSize',8,'Box','off');
set(ax,'FontName','Arial','FontSize',10,'Box','off','TickDir','out','XGrid','off','YGrid','off','LineWidth',.8);
exportgraphics(f,fullfile(fig,'R14_snow_threshold_robustness.png'),'Resolution',400);
end
fprintf('R14 complete. Conditional LOCO; bootstrap intervals descriptive; no independent regional thickness validation.\n');
end

function Y=predict(x,s,H)
% Rounded manuscript equation, identical to R07/R10/R11. Clip raw negative
% freeboard for the model only. All invalid rows removed beforehand.
x=max(x(:),0); s=s(:); L=865+125*min(x,.28); U=911-20*max(x-.20,0);
w=min(s./H,1); Y=L+(U-L).*w;
end
function w=groupweights(k)
% Every represented group receives identical total weight.
[~,~,ic]=unique(k); n=accumarray(ic,1); w=1./n(ic); w=w/sum(w); w=w(:);
end
function [i,lo,hi]=choose(loss,h,ref)
% Deterministic tie rule: choose the point nearest original rounded H.
% Report the full tied range so a flat objective cannot imply precision.
m=min(loss); j=find(loss<=m+1e-10*max(1,abs(m)));
lo=min(h(j));hi=max(h(j)); [~,k]=min(abs(h(j)-ref));i=j(k);
end
function T=curveRows(co,weight,group,h,Y,y,w)
e=Y-y; n=numel(h); N=numel(y);
T=table(repmat(co,n,1),repmat(weight,n,1),repmat(group,n,1),h(:),repmat(N,n,1), ...
 (w'*e)',sqrt(w'*(e.^2))',(w'*abs(e))',100*(w'*double(Y<890))',100*(w'*double(Y<890 & y>=890))', ...
 'VariableNames',{'Cohort','Weighting','Group','Threshold_cm','N','Bias','RMSE','MAE','LowPrediction_pct','FalseLow_pct'});
end
function [a,r]=snowfit(x,y,w)
a=NaN;r=NaN; d=sum(w.*x.^2); if d>0,a=sum(w.*x.*y)/d;end
 d=sum(w.*x);if d>0,r=sum(w.*y)/d;end
end
function q=quant(x,p)
% Linear empirical quantiles, no Statistics Toolbox required.
x=sort(x(isfinite(x))); q=nan(size(p)); if isempty(x),return;end
if numel(x)==1,q(:)=x;return;end
r=1+(numel(x)-1)*p; l=floor(r); u=ceil(r);
a=reshape(x(l),size(p)); b=reshape(x(u),size(p));
q=a+(b-a).*(r-l);
end
