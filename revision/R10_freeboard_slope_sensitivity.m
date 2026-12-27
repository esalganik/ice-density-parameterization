function R10_freeboard_slope_sensitivity
% R10 - Does low-snow freeboard dependence transfer to satellite scales?
% Inputs: R02, R07 and R04 MAT outputs. No NetCDF reads or original edits.
% Fixed snow thresholds (5 cm local; 9 cm hybrid/satellite), identical high
% branch and lower-branch cap in every experiment. Only low branch changes.
% Fitted constant and slope estimated within each training campaign subset.
% Diagnostic FB contains target density: reconstruction, not validation.
% Satellite FB independent of core weighing, but local target != regional truth.
% Prescribed anchors and snow thresholds are not independently withheld.
root=fileparts(mfilename('fullpath')); dat=fullfile(root,'data');
res=fullfile(root,'results'); fig=fullfile(root,'figures');
if ~isfolder(res), mkdir(res); end
if ~isfolder(fig), mkdir(fig); end
A=load(fullfile(dat,'R02_snow_model_validation.mat'),'P');
B=load(fullfile(dat,'R07_colocated_predictor_offsets.mat'),'Q');
P=A.P; Q=B.Q; Q=Q(Q.Valid,:);
L=P(P.Model=="DiagnosticFreeboard" & P.SnowProduct=="Measured" & P.Eligible,:);
H=P(P.Model=="DiagnosticFreeboard" & P.SnowProduct=="MERRA2" & P.Eligible,:);
assert(numel(unique(L.InputRow))==height(L) && numel(unique(H.InputRow))==height(H),'Duplicate R02 records');
assert(numel(unique(Q.InputRow))==height(Q),'Duplicate R07 records');
[tf,j]=ismember(Q.InputRow,L.InputRow); assert(all(tf),'R07 core absent from R02 measured subset');
[tf,k]=ismember(Q.InputRow,H.InputRow); assert(all(tf),'R07 core absent from R02 MERRA subset');
assert(all(abs(L.Observed_kgm3(j)-Q.Observed_kgm3)<1e-6),'Core density mismatch');
ok=isfinite(Q.SatFB_m)&isfinite(Q.SatSnow_m)&Q.SatSnow_m>=0 & ...
 isfinite(Q.Observed_kgm3)&isfinite(Q.Temperature_C)&isfinite(Q.CellTimeGroup)& ...
 isfinite(L.DiagnosticFreeboard_m(j))&isfinite(L.InputSnow_m(j))&L.InputSnow_m(j)>=0& ...
 isfinite(H.DiagnosticFreeboard_m(k))&isfinite(H.InputSnow_m(k))&H.InputSnow_m(k)>=0;
Q=Q(ok,:); j=j(ok); k=k(ok);
% Four cohorts: full local, and identical matched local/hybrid/satellite.
C={L,L(j,:),H(k,:),Q};
X={L.DiagnosticFreeboard_m,L.DiagnosticFreeboard_m(j),H.DiagnosticFreeboard_m(k),Q.SatFB_m};
S={L.InputSnow_m,L.InputSnow_m(j),H.InputSnow_m(k),Q.SatSnow_m};
cohorts=["Local full","Local matched","Hybrid matched","Satellite matched"];
crit=[.05 .05 .09 .09];
models=["Original","Constant fitted","Half slope","Slope fitted"];
M=table(); F=table(); E=table(); satFit=nan(4,2);
for c=1:4
 T=C{c}; x=X{c}; h=S{c}; y=T.Observed_kgm3; temp=T.Temperature_C; g=string(T.CampaignGroup);
 ok=isfinite(x)&isfinite(h)&h>=0&isfinite(y)&isfinite(temp)&~ismissing(g);
 T=T(ok,:); x=max(x(ok),0); h=h(ok); y=y(ok); temp=temp(ok); g=g(ok);
 n=numel(y); G=unique(g); assert(numel(G)>1,'Too few campaigns');
 if c==1, cells=(1:n)'; else, cells=Q.CellTimeGroup(ok); end
 fprintf('%s: %d cores, %d campaigns\n',cohorts(c),n,numel(G));
 for m=1:4
  p=fitbranch(m,x,h,y,crit(c)); full=estimate(x,h,crit(c),p);
  if c==4, satFit(m,:)=p; end
  F=[F; foldrow(cohorts(c),models(m),"All",n,n,p,x,h,y,crit(c))]; %#ok<AGROW>
  cv=nan(n,1);
  for i=1:numel(G)
   test=g==G(i); train=~test;
   q=fitbranch(m,x(train),h(train),y(train),crit(c));
   cv(test)=estimate(x(test),h(test),crit(c),q);
   F=[F;foldrow(cohorts(c),models(m),G(i),nnz(train),nnz(test),q,x(train),h(train),y(train),crit(c))]; %#ok<AGROW>
  end
  assert(all(isfinite(cv)),'Incomplete held-out predictions');
  Z=table(T.InputRow,g,repmat(cohorts(c),n,1),repmat(models(m),n,1),x,h,temp,y,full,cv, ...
   'VariableNames',{'InputRow','Campaign','Cohort','Model','FB_m','Snow_m','Temperature_C','Observed','Fit','LOCO'});
  E=[E;Z]; %#ok<AGROW>
  labels=["All","Cold","Warmer","Below snow threshold","Cold below threshold","Warmer below threshold"];
  groups={true(n,1),temp< -2.5,temp>=-2.5,h<crit(c),temp< -2.5 & h<crit(c),temp>=-2.5 & h<crit(c)};
  for e=1:2
   if e==1, pred=full; ev="Fit"; else, pred=cv; ev="LOCO"; end
   for a=1:numel(groups)
    q=groups{a}; if ~any(q), continue; end
    err=pred(q)-y(q); [~,~,ic]=unique(cells(q)); count=accumarray(ic,1); w=1./count(ic); w=w/sum(w);
    den=sum((y(q)-mean(y(q))).^2); r2=NaN; if den>0, r2=1-sum(err.^2)/den; end
    M=[M;table(cohorts(c),models(m),ev,labels(a),nnz(q),numel(count),mean(err),sqrt(mean(err.^2)),sum(w.*err),sqrt(sum(w.*err.^2)),r2,100*mean(pred(q)<890 & y(q)>=890), ...
      'VariableNames',{'Cohort','Model','Evaluation','Group','N','NCellIntervals','Bias','RMSE','CellBalancedBias','CellBalancedRMSE','R2','FalseLow_pct'})]; %#ok<AGROW>
   end
  end
 end
end
writetable(M,fullfile(res,'R10_metrics.csv')); writetable(F,fullfile(res,'R10_folds.csv')); writetable(E,fullfile(res,'R10_predictions.csv'));
disp(F(F.HeldOut=="All",:)); disp(M(M.Evaluation=="LOCO" & ismember(M.Group,["All","Cold below threshold","Warmer below threshold"]),:));
%% Pan-Arctic sensitivity on R04 common valid cells. Hold all loads fixed.
% Thickness is scaled relative to R04 manuscript thickness using its implied
% hydrostatic numerator, with constant seawater density 1024 kg/m3.
% This is density-only sensitivity, not a rerun of operational retrieval.
R=load(fullfile(dat,'R04_predictor_coverage.mat'),'HF','HS','RHOms','HIms','valid','W','D');
assert(isequal(size(R.HF),size(R.HS),size(R.W),size(R.valid),size(R.HIms),size(R.RHOms)),'R04 array size mismatch');
x=R.HF; h=R.HS; good=R.valid & isfinite(x)&isfinite(h)&h>=0&isfinite(R.W)&R.W>0 & isfinite(R.HIms)&R.HIms>0&isfinite(R.RHOms)&R.RHOms<1024;
x(~good)=NaN; h(~good)=NaN;
base=estimate(x,h,.09,[865 125]); loadNum=R.HIms.*(1024-R.RHOms);
baseHi=loadNum./(1024-base); U=table(); maps=nan([size(x,1),size(x,2),2,4]);
for m=1:4
 rho=estimate(x,h,.09,satFit(m,:)); hi=loadNum./(1024-rho);
 for a=1:2
  mo=[2 7]; sel=month(R.D)==mo(a); assert(any(sel),'Missing month');
  mask=good(:,:,sel); w=R.W(:,:,sel); w(~mask)=0;
  rr=rho(:,:,sel); b=base(:,:,sel); hh=hi(:,:,sel); bh=baseHi(:,:,sel);
  z=mask & isfinite(rr)&isfinite(hh)&isfinite(bh); ww=w(z); assert(~isempty(ww),'Empty region'); ww=ww/sum(ww);
  dr=rr(z)-b(z); dh=hh(z)-bh(z); rel=100*dh./bh(z);
  U=[U;table(mo(a),models(m),satFit(m,1),satFit(m,2),nnz(z),sum(ww.*rr(z)),sum(ww.*dr),sqrt(sum(ww.*dr.^2)),sum(ww.*dh),sum(ww.*rel),100*sum(ww(rr(z)<890)), ...
   'VariableNames',{'Month','Model','Intercept','Slope','NCells','MeanDensity','DensityChange','DensityChangeRMS','ThicknessChange_m','MeanRelativeThicknessChange_pct','LowDensityAreaTime_pct'})]; %#ok<AGROW>
  delta=rr-b; delta(~mask)=0; den=sum(w,3); mp=sum(w.*delta,3)./den; mp(den==0)=NaN; maps(:,:,a,m)=mp;
 end
end
writetable(U,fullfile(res,'R10_pan_arctic_sensitivity.csv')); disp(U);
save(fullfile(dat,'R10_freeboard_slope_sensitivity.mat'),'M','F','E','U','satFit','maps','models','cohorts');
%% Compact figure: held-out errors, low-snow branch curves, regional changes.
% Publication response uses no figure from this diagnostic.
% Set to true only for optional exploratory plotting.
makeExtraPlot = false;
if makeExtraPlot
f=figure('Color','w','Units','centimeters','Position',[2 2 19 13]); tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
colors=[.25 .25 .25;.72 .46 .20;.30 .58 .74;.22 .50 .37];
for a=1:2
 ax=nexttile(tl); hold(ax,'on'); co=cohorts(2+2*(a-1));
 gg=["All","Below snow threshold"]; vals=nan(2,4);
 for i=1:2, for m=1:4, q=M.Cohort==co & M.Model==models(m)&M.Evaluation=="LOCO"&M.Group==gg(i); if any(q), vals(i,m)=M.RMSE(q); end, end, end
 b=bar(ax,vals,'grouped'); for m=1:4,b(m).FaceColor=colors(m,:); b(m).EdgeColor='none';end
 xticks(ax,1:2); xticklabels(ax,{'All','Low snow'}); ylabel(ax,'RMSE (kg m^{-3})'); title(ax,sprintf('(%c) %s','a'+a-1,char(co)),'FontWeight','normal');
end
ax=nexttile(tl); hold(ax,'on'); xx=(0:.005:.4)';
for m=1:4, plot(ax,100*xx,estimate(xx,zeros(size(xx)),.09,satFit(m,:)),'Color',colors(m,:),'LineWidth',1.6);end
xlabel(ax,'Ice freeboard (cm)'); ylabel(ax,'Density (kg m^{-3})'); title(ax,'(c) Snow-free branches','FontWeight','normal');
ax=nexttile(tl); hold(ax,'on'); vals=nan(2,4);
for a=1:2, mo=[2 7]; for m=1:4, q=U.Month==mo(a)&U.Model==models(m); vals(a,m)=100*U.ThicknessChange_m(q);end,end
b=bar(ax,vals,'grouped'); for m=1:4,b(m).FaceColor=colors(m,:);b(m).EdgeColor='none';end
xticks(ax,1:2);xticklabels(ax,{'February','July'});ylabel(ax,'Mean thickness change (cm)');title(ax,'(d) Density-only sensitivity','FontWeight','normal');
lg=legend(ax,b,cellstr(models),'Orientation','horizontal','NumColumns',2,'Box','off');lg.Layout.Tile='south';
set(findall(f,'Type','axes'),'FontName','Arial','FontSize',10,'Box','on','TickDir','out','XGrid','off','YGrid','off');
exportgraphics(f,fullfile(fig,'R10_freeboard_slope_sensitivity.png'),'Resolution',300);
end
fprintf('R10 complete. Fixed snow thresholds/anchors; conditional LOCO. No regional validation or operational retrieval rerun.\n');
end
function p=fitbranch(m,x,h,y,crit)
% Constant fitted within original lower-branch range; optimized slope has
% fixed 865 intercept and 900 cap. A zero slope is admissible. Fit only
% training targets; no reoptimization of snow threshold. Grid makes capped
% slope search deterministic. Constant has one fitted degree of freedom.
if m==1,p=[865 125];return;end
if m==3,p=[865 62.5];return;end
w=min(h/crit,1); U=911-20*max(x-.20,0); v=1-w;
if m==2
 if sum(v.^2)<1e-12,p=[882.5 0];else,p=[min(900,max(865,sum(v.*(y-w.*U))/sum(v.^2))) 0];end
else
 slopes=0:1:300; err=nan(size(slopes));
 for i=1:numel(slopes), err(i)=mean((estimate(x,h,crit,[865 slopes(i)])-y).^2);end
 [~,i]=min(err); if max(err)-min(err)<1e-12,p=[865 125];else,p=[865 slopes(i)];end
end
end
function y=estimate(x,h,crit,p)
ok=isfinite(x)&isfinite(h)&h>=0; y=nan(size(x)); x=max(x(ok),0); w=min(h(ok)/crit,1);
L=min(900,p(1)+p(2)*x); U=911-20*max(x-.20,0); y(ok)=(1-w).*L+w.*U;
end
function T=foldrow(co,model,held,ntr,nte,p,x,h,y,crit)
T=table(co,model,held,ntr,nte,p(1),p(2),nnz(h<crit),sqrt(mean((estimate(x,h,crit,p)-y).^2)), ...
 'VariableNames',{'Cohort','Model','HeldOut','NTrain','NTest','Intercept','Slope','NTrainLowSnow','TrainRMSE'});
end
