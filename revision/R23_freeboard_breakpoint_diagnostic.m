function R23_freeboard_breakpoint_diagnostic(repoRoot)
% R23_FREEBOARD_BREAKPOINT_DIAGNOSTIC
% Compare the prescribed rising-linear/constant (capped bilinear) snow-free
% freeboard branch with hydrostatic transfer of the thickness branch and
% independently optimized breakpoints. Uses current R02/R07 CSVs only.
% No production script, parameterization, or manuscript figure is changed.
% All fits use measured snow and diagnostic freeboard; these scores are
% reconstruction, not independent prediction. Satellite predictors are used
% only for evaluation, with the same prescribed 9-cm transition in all cases.
% No Optimization Toolbox needed. Exact bounded linear LS at each breakpoint.
% Usage: R23_freeboard_breakpoint_diagnostic or (...repoRoot).
if nargin<1 || isempty(repoRoot), repoRoot=find_repo(); end
res=fullfile(repoRoot,'revision','results');
out=fullfile(res,'R23_freeboard_breakpoint');
P=readtable(fullfile(res,'R02_core_predictions.csv'),'TextType','string');
F=readtable(fullfile(res,'R02_fold_parameters.csv'),'TextType','string');
Q=readtable(fullfile(res,'R07_core_matchups.csv'),'TextType','string');
P=P(P.Model=="DiagnosticFreeboard" & P.SnowProduct=="Measured" & P.Eligible==1,:);
F=F(F.SnowProduct=="Measured",:);
assert(height(P)==107 && numel(unique(P.InputRow))==107,'Expected current R1 107-core R02 data.');
assert(all(F.Status=="OK"),'R02 contains unsuccessful folds.');
X=P.DiagnosticFreeboard_m; S=P.MeasuredSnow_m; Y=P.Observed_kgm3; C=string(P.CampaignGroup);
assert(all(isfinite([X S Y]),'all') && all(X>=0 & S>=0));
assert(max(abs(X-max(P.Thickness_m-(Y.*P.Thickness_m+P.SnowDensity_kgm3.*S)/1024,0)))<1e-8,'Diagnostic FB differs from production equation.');
groups=unique(C); assert(numel(groups)==7,'Expected seven Arctic Ocean campaigns.');
Q=Q(Q.Valid==1,:); [ok,ix]=ismember(Q.InputRow,P.InputRow);
assert(height(Q)==85 && all(ok) && numel(unique(ix))==85,'Expected current R07 85 matchups.');
assert(max(abs(Q.Observed_kgm3-Y(ix)))<1e-8 && all(string(Q.CampaignGroup)==C(ix)),'R07/R02 mismatch.');
assert(all(isfinite([Q.SatFB_m Q.SatSnow_m Q.CellTimeGroup]),'all') && all(Q.SatSnow_m>=0));
% Search the original bootstrap range (15--35 cm); extended grid is a
% separate sensitivity to bounds, not a change to the original constraints.
G=(.10:.0025:.45)'; main=G>=.15-1e-10 & G<=.35+1e-10;
% a=intercept, b=plateau. Original bootstrap bounds plus nonnegative slope.
% For each fixed breakpoint the feasible polygon is convex, hence exact LS
% is either unconstrained LS inside it or the optimum on one of its edges.
V=[830 895;895 895;900 900;900 905;830 905];
names=["Original";"20cm_fixed_anchors";"Hydrostatic_fixed_anchors"; ...
 "Hydrostatic_thickness_anchors";"Exact_hydrostatic_transfer"; ...
 "20cm_refit_anchors";"Hydrostatic_refit_anchors";"28cm_refit_anchors"; ...
 "Optimized_fixed_anchors";"Optimized_all";"Optimized_extended";"Snowfree_only_fit"];
n=height(P); m=numel(names); ng=numel(G);
fit=nan(n,m); cv=fit; sf=nan(height(Q),m); scv=sf;
profFit=nan(n,ng); profCV=profFit; fixedFit=profFit; fixedCV=profFit;
coeff=table(); folds=table();
for j=0:numel(groups)
    if j==0, tr=true(n,1); te=tr; label="All"; eval="Fit";
    else, te=C==groups(j); tr=~te; label=groups(j); eval="LOCO"; end
    iF=F.Evaluation==eval & F.WithheldGroup==label;
    B=F(iF & F.Model=="DiagnosticFreeboard",:); H=F(iF & F.Model=="Thickness",:);
    assert(height(B)==1 && height(H)==1 && B.NTrain==nnz(tr) && H.NTrain==nnz(tr),'Missing or stale R02 fold.');
    p0=[B.P1 B.P2 B.P5]; t=[H.P1 H.P2 H.P5]; snow=[B.SnowLow_m B.SnowHigh_m];
    assert(max(abs(p0-[865 900 .28]))<1e-7,'Production branch differs from expected R1.');
    assert(snow(1)>=0 && snow(2)>snow(1),'Invalid R02 snow thresholds.');
    % Snow-free hydrostatic equivalent of the thickness plateau.
    fh=t(3)*(1-t(2)/1024);
    assert(fh>0 && t(2)>=t(1) && t(3)>0 && 1024-t(1)-2*(t(2)-t(1))>0,'Nonmonotonic thickness/freeboard mapping.');
    r0=predict(p0,X(te),S(te),snow,false,t,true);
    if j==0, ref=P.Fitted_kgm3(te); else, ref=P.LOCO_kgm3(te); end
    assert(max(abs(r0-ref))<1e-7,'R02 baseline reproduction failed.');
    x=X(tr); s=S(tr); y=Y(tr); w=weight(s,snow);
    a=nan(ng,3); loss=nan(ng,1); lossFixed=loss; only=loss; ao=a;
    z=s==0; assert(nnz(z)>=3,'Too few snow-free training observations.');
    for k=1:ng
        h=G(k);
        a(k,:)=fit_anchors(x,w,y,h,V);
        loss(k)=rm(predict(a(k,:),x,s,snow,false,t,true)-y);
        f=[p0(1:2) h]; lossFixed(k)=rm(predict(f,x,s,snow,false,t,true)-y);
        ao(k,:)=fit_anchors(x(z),zeros(nnz(z),1),y(z),h,V);
        only(k)=rm(predict(ao(k,:),x(z),s(z),snow,false,t,true)-y(z));
        if j==0
            profFit(te,k)=predict(a(k,:),X(te),S(te),snow,false,t,true);
            fixedFit(te,k)=predict(f,X(te),S(te),snow,false,t,true);
        else
            profCV(te,k)=predict(a(k,:),X(te),S(te),snow,false,t,true);
            fixedCV(te,k)=predict(f,X(te),S(te),snow,false,t,true);
        end
    end
    i1=argmin(lossFixed,main); i2=argmin(loss,main); i3=argmin(loss,true(ng,1)); i4=argmin(only,main);
    A=[p0; p0(1:2) .20; p0(1:2) fh; t(1:2) fh; t(1:2) fh; ...
        fit_anchors(x,w,y,.20,V);fit_anchors(x,w,y,fh,V);fit_anchors(x,w,y,.28,V); ...
        p0(1:2) G(i1); a(i2,:); a(i3,:); ao(i4,:)];
    if j==0, AFull=A; TFull=t; hPhysical=fh; snowFull=snow; end
    for k=1:m
        exact=k==5;
        yhat=predict(A(k,:),X(te),S(te),snow,exact,t,true);
        % R07 uses the unbounded snow-covered slope in its satellite
        % calculation (unlike R02, which caps it at 0.35 m). Preserve each
        % existing implementation exactly for its corresponding comparison.
        zq=te(ix);
        qhat=predict(A(k,:),Q.SatFB_m(zq),Q.SatSnow_m(zq),[0 .09],exact,t,false);
        if j==0, fit(te,k)=yhat; sf(zq,k)=qhat;
        else, cv(te,k)=yhat; scv(zq,k)=qhat; end
        a0=A(k,1); b=A(k,2); h=A(k,3);
        coeff=[coeff;table(names(k),label,nnz(tr),nnz(z),fh,a0,b,h,(b-a0)/h,snow(1),snow(2), ...
            rm(predict(A(k,:),x,s,snow,exact,t,true)-y), ...
            'VariableNames',{'Model','Fold','NTrain','NSnowfreeTrain','EquivalentFB_m','Intercept','Plateau','Breakpoint_m','SecantSlope','SnowLow_m','SnowHigh_m','TrainRMSE'})]; %#ok<AGROW>
        folds=[folds;table(names(k),label,nnz(te),rm(yhat-Y(te)),mean(yhat-Y(te)), ...
            'VariableNames',{'Model','Fold','N','RMSE','Bias'})]; %#ok<AGROW>
    end
    fprintf('Completed %s: equivalent %.2f cm, optimized %.2f cm, extended %.2f cm.\n',label,100*fh,100*G(i2),100*G(i3));
end
assert(all(isfinite([fit cv]),'all') && all(isfinite([sf scv]),'all'));
assert(max(abs(sf(:,1)-Q.Satellite9))<1e-7,'R07 satellite baseline reproduction failed.');
% Independent predictors do not imply independent density targets. scv uses
% only local reconstruction training outside the held-out campaign.
M=table(); L=table();
for k=1:m
    M=[M;table(names(k),AFull(k,1),AFull(k,2),AFull(k,3),rm(fit(:,k)-Y),rm(cv(:,k)-Y), ...
        balanced(cv(:,k)-Y,C),rm(cv(S==0,k)-Y(S==0)),rm(sf(:,k)-Q.Observed_kgm3), ...
        rm(scv(:,k)-Q.Observed_kgm3),balanced(scv(:,k)-Q.Observed_kgm3,Q.CellTimeGroup), ...
        mean(scv(:,k)-Q.Observed_kgm3),'VariableNames',{'Model','Intercept','Plateau','Breakpoint_m','LocalFitRMSE','LocalLOCORMSE','LocalEqualCampaignRMSE','SnowfreeLOCORMSE','SatelliteFitRMSE','SatelliteLOCORMSE','SatelliteEqualCellLOCORMSE','SatelliteLOCOBias'})]; %#ok<AGROW>
    % Low-snow diagnostic is important because covered ice is unchanged.
    for a=1:3
        if a==1, mask=Q.SatSnow_m<.09; lab="Satellite_low_snow";
        elseif a==2, mask=Q.SatSnow_m<.09 & Q.Temperature_C< -2.5; lab="Satellite_cold_low_snow";
        else, mask=Q.SatSnow_m>=.09; lab="Satellite_covered"; end
        e=scv(mask,k)-Q.Observed_kgm3(mask);
        L=[L;table(names(k),lab,nnz(mask),rm(e),mean(e),'VariableNames',{'Model','Subset','N','LOCORMSE','LOCOBias'})]; %#ok<AGROW>
    end
end
M.DeltaLocalLOCO=M.LocalLOCORMSE-M.LocalLOCORMSE(1);
M.DeltaSatelliteLOCO=M.SatelliteLOCORMSE-M.SatelliteLOCORMSE(1);
% Fixed-breakpoint LOCO profiles are descriptive: selecting the best grid
% point on this curve is not an unbiased held-out score. Optimized_all above
% chooses the breakpoint separately in each training fold.
Profile=table(G,main, sqrt(mean((profFit-Y).^2,1))',sqrt(mean((profCV-Y).^2,1))', ...
    sqrt(mean((fixedFit-Y).^2,1))',sqrt(mean((fixedCV-Y).^2,1))', ...
    sum((S==0)&X<G',1)',sum((S==0)&X>=G',1)', ...
    'VariableNames',{'Breakpoint_m','OriginalRange','RefitFitRMSE','RefitFixedBreakpointLOCORMSE','FixedAnchorsFitRMSE','FixedAnchorsFixedBreakpointLOCORMSE','SnowfreeBelow','SnowfreeAtOrAbove'});
Pout=P(:,{'InputRow','CampaignGroup','Core','Thickness_m','MeasuredSnow_m','DiagnosticFreeboard_m','Observed_kgm3'});
Qout=Q(:,{'InputRow','CampaignGroup','Core','SatFB_m','SatSnow_m','Observed_kgm3','CellTimeGroup'});
for k=1:m
    Pout.(char("Fit_"+names(k)))=fit(:,k); Pout.(char("LOCO_"+names(k)))=cv(:,k);
    Qout.(char("Fit_"+names(k)))=sf(:,k); Qout.(char("LOCO_"+names(k)))=scv(:,k);
end
if ~isfolder(out),mkdir(out);end
writetable(M,fullfile(out,'R23_metrics.csv')); writetable(coeff,fullfile(out,'R23_coefficients.csv'));
writetable(folds,fullfile(out,'R23_fold_metrics.csv')); writetable(L,fullfile(out,'R23_satellite_subgroups.csv'));
writetable(Profile,fullfile(out,'R23_breakpoint_profile.csv')); writetable(Pout,fullfile(out,'R23_local_predictions.csv'));
writetable(Qout,fullfile(out,'R23_satellite_predictions.csv'));
% Publication response uses no figure from this diagnostic.
% Set to true only for optional exploratory plotting.
makeExtraPlot = false;
if makeExtraPlot
f=figure('Color','w','Position',[80 80 1100 760]); tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
a=nexttile(tl); hold(a,'on'); z=S==0;
scatter(a,X(z),Y(z),30,[.35 .35 .35],'filled','DisplayName','Snow-free cores');
xg=linspace(0,max(.35,max(X(z))),301)'; selected=[1 3 5 7 10]; colors=lines(numel(selected));
for j=1:numel(selected),k=selected(j);plot(a,xg,predict(AFull(k,:),xg,zeros(size(xg)),snowFull,k==5,TFull,true),'Color',colors(j,:),'LineWidth',1.6,'DisplayName',strrep(names(k),'_',' '));end
xlabel(a,'Ice freeboard (m)');ylabel(a,'Density (kg m^{-3})');legend(a,'Location','southeast','FontSize',9);
a=nexttile(tl); hold(a,'on'); plot(a,100*G,Profile.RefitFitRMSE,'LineWidth',1.6,'DisplayName','Refit anchors: fit');plot(a,100*G,Profile.RefitFixedBreakpointLOCORMSE,'LineWidth',1.6,'DisplayName','Refit anchors: fixed-break LOCO');plot(a,100*G,Profile.FixedAnchorsFitRMSE,'--','LineWidth',1.4,'DisplayName','Fixed anchors: fit');plot(a,100*G,Profile.FixedAnchorsFixedBreakpointLOCORMSE,'--','LineWidth',1.4,'DisplayName','Fixed anchors: fixed-break LOCO');xline(a,100*hPhysical,':','Equivalent','HandleVisibility','off');xline(a,28,':','Current','HandleVisibility','off');xlabel(a,'Freeboard breakpoint (cm)');ylabel(a,'Reconstruction RMSE (kg m^{-3})');legend(a,'Location','best','FontSize',9);
a=nexttile(tl); hold(a,'on'); K=coeff(coeff.Model=="Optimized_all" | coeff.Model=="Hydrostatic_refit_anchors",:); labs=["All";groups];
for j=1:numel(labs), z=K.Fold==labs(j); vals=K.Breakpoint_m(z); typ=K.Model(z); plot(a,[j j],100*vals,'-','Color',[.7 .7 .7],'HandleVisibility','off'); plot(a,j,100*vals(typ=="Optimized_all"),'o','Color',[.15 .45 .75],'MarkerFaceColor',[.15 .45 .75]);plot(a,j,100*vals(typ=="Hydrostatic_refit_anchors"),'s','Color',[.75 .35 .15]);end
xticks(a,1:numel(labs));xticklabels(a,labs);xtickangle(a,35);ylabel(a,'Breakpoint (cm)');title(a,'Circles: optimized; squares: thickness-equivalent');yline(a,28,':');
a=nexttile(tl); hold(a,'on'); plot(a,M.LocalLOCORMSE,1:m,'o','DisplayName','Local reconstruction LOCO');plot(a,M.SatelliteLOCORMSE,1:m,'s','DisplayName','Satellite transfer LOCO');yticks(a,1:m);yticklabels(a,strrep(names,'_',' '));set(a,'YDir','reverse');xlabel(a,'RMSE (kg m^{-3})');legend(a,'Location','best','FontSize',9);
axs=findall(f,'Type','axes');set(axs,'Box','on','FontSize',10,'TickDir','out');
exportgraphics(f,fullfile(out,'R23_freeboard_breakpoint.png'),'Resolution',300);
end
fprintf('\nFull-fit hydrostatic equivalent: %.3f m (thickness %.3f m, plateau %.2f kg/m3).\n',hPhysical,TFull(3),TFull(2));
fprintf('Snow-free cores: %d; satellite low-snow cores: %d.\n',nnz(S==0),nnz(Q.SatSnow_m<.09));
disp(M); disp(L(L.Subset=="Satellite_cold_low_snow",:));
fprintf('Fixed-breakpoint profile is descriptive; optimized model LOCO is training-only.\n');
fprintf('Prefer a physically constrained model if skill differences are small; no automatic replacement.\nOutputs: %s\n',out);
end

function w=weight(s,b),w=min(max((s-b(1))/(b(2)-b(1)),0),1);end
function y=predict(p,x,s,b,exact,t,cap)
x=max(x,0); w=weight(s,b); high=911-20*max(x-.20,0); if cap,high=max(high,908);end
if exact
    % Solve hf=h*(1-rho(h)/1024) for the rising thickness branch.
    A=1024-t(1); slope=(t(2)-t(1))/t(3); hcrit=t(3)*(1-t(2)/1024);
    xx=min(x,hcrit); h=2*1024*xx./(A+sqrt(max(A^2-4*slope*1024*xx,0)));
    low=t(1)+slope*h; low(x>=hcrit)=t(2);
else
    low=p(1)+(p(2)-p(1))*min(x/p(3),1);
end
y=(1-w).*low+w.*high;
end
function p=fit_anchors(x,w,y,h,V)
% Fixed h: linear in two density anchors. Enumerate polygon edges exactly.
u=min(max(x/h,0),1); A=[(1-w).*(1-u),(1-w).*u];
b=y-w.*max(911-20*max(x-.20,0),908);
q=pinv(A)*b; candidates=V;
if q(1)>=830 && q(1)<=900 && q(2)>=895 && q(2)<=905 && q(2)>=q(1),candidates=[candidates;q'];end
for k=1:size(V,1)
    v=V(k,:)'; d=V(mod(k,size(V,1))+1,:)'-v; ad=A*d;
    if sum(ad.^2)>0, t=max(0,min(1,ad'*(b-A*v)/sum(ad.^2)));else,t=0;end
    candidates=[candidates;(v+t*d)']; %#ok<AGROW>
end
[~,i]=min(sum((A*candidates'-b).^2,1));p=[candidates(i,:) h];
end
function i=argmin(v,z),ids=find(z);[~,j]=min(v(ids));i=ids(j);end
function a=rm(e),a=sqrt(mean(e.^2));end
function a=balanced(e,g),a=sqrt(mean(splitapply(@(v)mean(v.^2),e,findgroups(g))));end
function root=find_repo()
root=pwd; start=root;
while ~isfile(fullfile(root,'revision','results','R02_core_predictions.csv'))
    p=fileparts(root);if strcmp(p,root),root=fileparts(mfilename('fullpath'));break;end;root=p;
end
if ~isfile(fullfile(root,'revision','results','R02_core_predictions.csv'))
    while true
        p=fileparts(root);if strcmp(p,root),error('Cannot locate R1 from %s; pass repoRoot explicitly.',start);end;root=p;
        if isfile(fullfile(root,'revision','results','R02_core_predictions.csv')),break;end
    end
end
end
