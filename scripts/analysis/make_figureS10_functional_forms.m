function make_figureS10_functional_forms(mode)
% R18_FUNCTIONAL_FORMS_COMPARISON  Observational and predictive comparison
% of alternative temperature and warm-thickness functional forms.
%
% Run after R01_cross_validation (or run_all). No other scripts are changed.
% R18_functional_forms_comparison('plot') reuses the saved R18 tables
% and regenerates only the single summary figure, without refitting.
% All models use the same 126 measured laboratory densities and the same
% leave-one-campaign-out folds, including N-ICE2015. Only the 107 pack-ice
% observations are plotted, matching R17; the fit is NOT a pack-only fit.
%
% The published grid-fit model is an unchanged benchmark. Seven comparable
% continuous bounded least-squares refits use the same cold-branch anchors,
% density bounds and data. Temperature and thickness scales are allowed to
% vary over wider ranges than the original manuscript grid. This separates
% the effects of functional form from those of the original grid search.
% No coefficients from a withheld campaign are used in its refits; all
% starts and bounds below are fixed in advance. Cold-branch anchors and
% the density-bound choices are common prescribed assumptions, so the
% comparison remains conditional on that physical model family.
%
% Primary metrics: pooled and equal-campaign-weighted LOCO RMSE. Full-fit
% RMSE, R2, LOCO MAE, bias and nominal fitted parameter count are also saved.
% AICc is a secondary descriptive comparison of continuous full fits only,
% assuming independent Gaussian errors (not guaranteed within campaigns).
% No significance/equivalence claim is inferred from small RMSE differences.
% Requires Optimization Toolbox (lsqnonlin). No additional input data.
%
% Methodological context:
% Toms & Lesperance (2003), Ecology 84, 2034-2041, doi:10.1890/02-0472.
% Roberts et al. (2017), Ecography 40, 913-929, doi:10.1111/ecog.02881.
% Tredennick et al. (2021), Ecology 102, e03336, doi:10.1002/ecy.3336.

if nargin<1, mode='fit'; end
mode=validatestring(mode,{'fit','plot'});
repoRoot=fileparts(fileparts(fileparts(mfilename('fullpath'))));
root=repoRoot;
fn = fullfile(root,'data','processed','R01_cross_validation.mat');
assert(isfile(fn),'Run R01_cross_validation first: missing %s',fn);
S = load(fn,'P','pFull','cfg'); P=S.P; cfg=S.cfg; orig=S.pFull(:)';
T=P.Temperature_C(:); H=P.Thickness_m(:); Y=P.Observed_kgm3(:);
C=string(P.CampaignGroup(:)); pack=string(P.Setting(:))=="Pack ice";
n=numel(Y); groups=unique(C,'stable');
assert(n==126 && nnz(pack)==107 && nnz(C=="CIRFA22")==9 && numel(groups)==8, ...
    'Unexpected sample composition. R18 is configured for the current 126-core R1 dataset.');
assert(all(isfinite(T)&isfinite(H)&isfinite(Y)&T<0&H>0) && ...
    all(isfinite(P.Fitted_kgm3)) && all(isfinite(P.LOCO_kgm3)), ...
    'Invalid R01 predictors or predictions; regenerate R01.');
assert(numel(orig)==5 && all(isfinite(orig)),'Invalid R01 coefficients.');

% Parameter vector for all continuous refits:
% [cold origin, warm plateau, warm density deficit at h=0, h scale,
%  positive temperature scale, temperature shape, smooth-cap width].
% At T=0, warm density is plateau minus deficit*f(h), f(0)=1.
% Piecewise warm branch: f(h)=max(1-h/hscale,0).
% Exponential warm branch: f(h)=exp(-log(20)*h/hscale), i.e. 95% of
% the initial deficit removed at hscale. Smooth cap: normalized softplus,
% approaching the hard cap as width approaches zero.
% Logistic temperature: normalized logistic weight, exactly zero at T=0.
% Power temperature: bounded power of the piecewise temperature weight.
% The fixed full-range linear comparator uses -12.5 to 0 C, as in R01b.
% hscale and Tscale do not have identical physical meanings for every form.
base=[908 900 50 2.1 2.5 .5 .15];
lower=[min(cfg.rho_cold_0_grid) min(cfg.rho_warm_plateau_grid) 0 .5 .5 .1 .02];
upper=[max(cfg.rho_cold_0_grid) max(cfg.rho_warm_plateau_grid) ...
    min(cfg.rho_warm_plateau_grid)-800 4 8 4 .8];
% The common warm deficit bound keeps the extrapolated zero-thickness warm
% density >=800 kg/m3. It is not a measured density at h=0.
% Scale bounds are intentionally shared and wider than R01's original grid;
% logistic midpoint and exponential scale are not sharp breakpoints.

names=["Original piecewise";"Piecewise refit";"Linear T (fixed scale)"; ...
    "Logistic T";"Power T";"Exponential h";"Smooth cap h";"Logistic T + smooth cap h"];
ids=["Original";"Piecewise";"LinearT";"LogisticT";"PowerT"; ...
    "ExponentialH";"SmoothCapH";"JointSmooth"];
% Model indices for local prediction function: 1=piecewise, 2=linear T,
% 3=logistic T, 4=power T, 5=exponential h, 6=smooth cap h, 7=joint smooth.
active={1:5,[1 2 3 4],[1 2 3 4 5 6],[1 2 3 4 5 6],1:5, ...
    [1 2 3 4 5 7],1:7};
k=[5;cellfun(@numel,active(:))]; M=numel(names);
% Plot-only mode uses the exact saved full-fit coefficients and evaluation
% metrics, not rounded console values. The previous R18 fit need not rerun.
if strcmp(mode,'plot')
    outRes=fullfile(root,'results');
    metrics=readtable(fullfile(outRes,'R18_functional_forms_metrics.csv'),'TextType','string');
    coeff=readtable(fullfile(outRes,'R18_functional_forms_coefficients.csv'),'TextType','string');
    Q=readtable(fullfile(outRes,'R18_functional_forms_predictions.csv'),'TextType','string');
    assert(height(Q)==n && isequal(Q.InputRow,P.InputRow) && ...
        max(abs(Q.Observed_kgm3-Y))<1e-8 && ...
        max(abs(Q.Temperature_C-T))<1e-8 && max(abs(Q.Thickness_m-H))<1e-8 && ...
        all(string(Q.CampaignGroup)==C) && all(string(Q.Setting)==string(P.Setting)), ...
        'R18 saved results do not match R01. Run R18 without the plot option.');
    pars=repmat(base,M,1);
    fields={'ColdOrigin_kgm3','WarmPlateau_kgm3','WarmZeroThicknessDeficit_kgm3', ...
        'Hscale_m','TscaleAbs_C','Tshape','CapWidth_m'};
    for j=1:M
        q=string(coeff.Model)==names(j) & string(coeff.WithheldCampaign)=="Full";
        assert(nnz(q)==1,'Expected one full fit for %s.',names(j));
        z=coeff{q,fields}; use=isfinite(z); pars(j,use)=z(use);
        assert(max(abs(predict(pars(j,:),T,H,max(1,j-1),cfg)-Q.(char("Fit_"+ids(j)))))<1e-7, ...
            'Saved coefficients and predictions disagree for %s.',names(j));
    end
    draw_summary(root,T,H,Y,pack,orig,cfg,pars,metrics,names);
    return
end
assert(exist('lsqnonlin','file')~=0,'R18 requires Optimization Toolbox (lsqnonlin).');
opt=optimoptions('lsqnonlin','Display','off','MaxFunctionEvaluations',5000, ...
    'MaxIterations',1000,'FunctionTolerance',1e-10,'StepTolerance',1e-10, ...
    'OptimalityTolerance',1e-10);

Pfit=nan(n,M); Pcv=nan(n,M); pars=nan(M,7);
pars(1,:)=[orig(5) orig(2) orig(3)*orig(4) orig(4) -orig(1) .5 .15];
Pfit(:,1)=P.Fitted_kgm3; Pcv(:,1)=P.LOCO_kgm3;
assert(max(abs(predict(pars(1,:),T,H,1,cfg)-Pfit(:,1)))<1e-8, ...
    'R18 piecewise equation differs from saved R01 predictions.');
coeff=coefficient_row(names(1),"Full",n,pars(1,:),1,1:5,NaN,NaN,"Original grid fit");
% Preserve the original benchmark LOCO coefficients, not a reconstruction
% using the full-data coefficients. They are already stored by R01.
fprintf('\nR18: functional-form comparison; N=%d (pack ice %d), %d campaigns.\n',n,nnz(pack),numel(groups));
fprintf('Original model predictions reproduced. Fitting alternatives with identical folds.\n');
for m=1:7
    j=m+1; a=active{m};
    [p,ns,flag,bound]=fit_model(T,H,Y,m,a,base,lower,upper,opt,cfg);
    pars(j,:)=p; Pfit(:,j)=predict(p,T,H,m,cfg);
    coeff=[coeff;coefficient_row(names(j),"Full",n,p,m,a,ns,flag,bound)]; %#ok<AGROW>
    for g=1:numel(groups)
        te=C==groups(g); tr=~te;
        [p,ns,flag,bound]=fit_model(T(tr),H(tr),Y(tr),m,a,base,lower,upper,opt,cfg);
        Pcv(te,j)=predict(p,T(te),H(te),m,cfg);
        coeff=[coeff;coefficient_row(names(j),groups(g),nnz(tr),p,m,a,ns,flag,bound)]; %#ok<AGROW>
    end
    assert(all(isfinite(Pcv(:,j))) && all(isfinite(Pfit(:,j))), ...
        'Incomplete predictions for %s.',names(j));
    fprintf('  %-29s fit RMSE %.3f; LOCO RMSE %.3f\n',names(j), ...
        sqrt(mean((Pfit(:,j)-Y).^2)),sqrt(mean((Pcv(:,j)-Y).^2)));
end

% Metrics on exactly the same observations and folds. All-ice comparison
% includes the singleton N-ICE2015; the pack-only rows are evaluation
% subsets of the same fits. Equal-campaign RMSE is sqrt(mean(campaign MSE)),
% not an arithmetic average of campaign RMSEs. Small campaigns receive the
% same weight as MOSAiC in that sensitivity statistic.
metrics=table(); perCampaign=table();
for subset=["All ice","Pack ice"]
    use=true(n,1); if subset=="Pack ice",use=pack;end
    ys=Y(use); cs=C(use); ng=numel(unique(cs));
    bRMSE=sqrt(mean((Pcv(use,1)-ys).^2));
    refRMSE=sqrt(mean((Pcv(use,2)-ys).^2));
    for j=1:M
        ef=Pfit(use,j)-ys; ev=Pcv(use,j)-ys;
        sse=sum(ef.^2); sst=sum((ys-mean(ys)).^2);
        fitRMSE=sqrt(mean(ef.^2)); locoRMSE=sqrt(mean(ev.^2));
        bal=sqrt(mean(splitapply(@(v) mean(v.^2),ev,findgroups(cs))));
        aicc=NaN;
        if subset=="All ice" && j>1
            K=k(j)+1; % fitted coefficients plus Gaussian error variance
            aicc=numel(ys)*log(sse/numel(ys))+2*K+2*K*(K+1)/(numel(ys)-K-1);
        end
        metrics=[metrics;table(subset,names(j),k(j),numel(ys),ng,fitRMSE, ...
            1-sse/sst,locoRMSE,1-sum(ev.^2)/sst,mean(abs(ev)),mean(ev),bal, ...
            locoRMSE-bRMSE,locoRMSE-refRMSE,aicc,'VariableNames', ...
            {'Subset','Model','NFitParameters','N','NCampaigns','FitRMSE_kgm3','FitR2', ...
            'LOCORMSE_kgm3','LOCOR2','LOCOMAE_kgm3','LOCOBias_kgm3', ...
            'EqualCampaignRMSE_kgm3','DeltaLOCOvsOriginal_kgm3', ...
            'DeltaLOCOvsPiecewiseRefit_kgm3','AICc_iid'})]; %#ok<AGROW>
    end
end
metrics.DeltaAICc_iid=nan(height(metrics),1);
q=isfinite(metrics.AICc_iid); metrics.DeltaAICc_iid(q)=metrics.AICc_iid(q)-min(metrics.AICc_iid(q));
for g=1:numel(groups)
    q=C==groups(g); baseline=sqrt(mean((Pcv(q,2)-Y(q)).^2));
    for j=1:M
        e=Pcv(q,j)-Y(q); rm=sqrt(mean(e.^2));
        perCampaign=[perCampaign;table(groups(g),names(j),nnz(q),rm,mean(e), ...
            mean(abs(e)),rm-baseline,'VariableNames',{'Campaign','Model','N', ...
            'LOCORMSE_kgm3','LOCOBias_kgm3','LOCOMAE_kgm3','DeltaLOCOvsPiecewiseRefit_kgm3'})]; %#ok<AGROW>
    end
end

% Write only R18-prefixed files; no changes to any R01/R01b/R17 outputs.
outFig=fullfile(root,'figures'); outRes=fullfile(root,'results');
if ~isfolder(outFig),mkdir(outFig);end
if ~isfolder(outRes),mkdir(outRes);end
writetable(metrics,fullfile(outRes,'R18_functional_forms_metrics.csv'));
writetable(coeff,fullfile(outRes,'R18_functional_forms_coefficients.csv'));
writetable(perCampaign,fullfile(outRes,'R18_functional_forms_campaign_metrics.csv'));
Q=P(:,{'InputRow','Dataset','CampaignGroup','Core','Setting','Temperature_C','Thickness_m','Observed_kgm3'});
for j=1:M
    Q.(char("Fit_"+ids(j)))=Pfit(:,j); Q.(char("LOCO_"+ids(j)))=Pcv(:,j);
end
writetable(Q,fullfile(outRes,'R18_functional_forms_predictions.csv'));
draw_summary(root,T,H,Y,pack,orig,cfg,pars,metrics,names);
A=metrics(metrics.Subset=="All ice",:);

fprintf('\nAll-ice model comparison (N=%d, all campaigns including N-ICE2015):\n',n);
show={'Model','NFitParameters','FitRMSE_kgm3','FitR2','LOCORMSE_kgm3', ...
    'EqualCampaignRMSE_kgm3','DeltaLOCOvsPiecewiseRefit_kgm3','DeltaAICc_iid'};
disp(A(:,show));
fprintf('Pack-ice evaluation (N=%d; same all-ice calibrations):\n',nnz(pack));
disp(metrics(metrics.Subset=="Pack ice",{'Model','FitRMSE_kgm3','LOCORMSE_kgm3','EqualCampaignRMSE_kgm3'}));
fprintf('AICc assumes independent errors and is descriptive; inspect campaign metrics and bound hits before interpretation.\n');
fprintf('Saved R18 outputs in %s\n',root);
end

function draw_summary(root,T,H,Y,pack,orig,cfg,pars,metrics,names)
% One response figure: the two relationships where alternative shapes
% can matter, followed by their calibration and held-out prediction errors.
% The unchanged R17 figure separately explains the cold/thick behaviour.
% All observations in the scatter panels are measured pack-ice densities;
% curves are conditional slices of the all-ice fits at the group median.
Tc=orig(1); hc=orig(4);
thin=pack & H<1; warm=pack & T>Tc;
href=median(H(thin)); tref=median(T(warm));
assert(any(thin)&&any(warm),'Empty plot subset.');
A=metrics(string(metrics.Subset)=="Pack ice",:);
[ok,idx]=ismember(names,string(A.Model));
assert(all(ok)&&height(A)==numel(names),'Unexpected R18 metrics table.');
A=A(idx,:); assert(all(A.N==nnz(pack)),'Inconsistent pack-ice metrics.');
fig=figure('Color','w','Units','centimeters','Position',[2 2 23 19], ...
    'Name','R18: functional-form justification','NumberTitle','off');
pos=[.105 .61 .36 .30; .61 .61 .36 .30; .35 .095 .61 .365];
ax=gobjects(3,1);
for i=1:3
    ax(i)=axes(fig,'Units','normalized','Position',pos(i,:)); hold(ax(i),'on');box(ax(i),'on');
    set(ax(i),'FontName','Arial','FontSize',10,'LineWidth',.8,'TickDir','out', ...
        'Layer','top','XGrid','off','YGrid','off');
    text(ax(i),-.145,1.035,sprintf('(%c)',char(96+i)),'Units','normalized', ...
        'FontName','Arial','FontSize',10,'HorizontalAlignment','left', ...
        'VerticalAlignment','bottom','Clipping','off');
end
% Neutral observations; consistent solid piecewise reference; alternatives
% use contrasting line styles. No almost identical original/refit overlay.
clr=[.12 .12 .12;.14 .40 .65;.55 .55 .55;.80 .32 .13; ...
    .19 .52 .39;.48 .33 .66;.72 .22 .30;.35 .35 .35];
styles={'-','-','--','--',':','--',':','--'};
yL=[floor(min(Y(pack))/10)*10-2 ceil(max(Y(pack))/10)*10+2];
for i=1:2
    a=ax(i); handles=gobjects(8,1);
    if i==1
        use=thin; obsX=T; tt=grid_with_break(T(use),Tc); hh=href+zeros(size(tt)); x=tt;
        order=[3 4 5 2]; leg=[2 3 4 5]; labels={'Piecewise','Linear','Logistic','Power'};
        xlim(a,[floor(min(T(use))) 0]); xlabel(a,'Ice temperature (\circC)');
        title(a,sprintf('Thin ice (h < 1 m; N = %d)',nnz(use)),'FontWeight','normal');
        label=sprintf('Curves at h = %.2f m',href);
        xline(a,Tc,'--','Color',[.78 .78 .78],'HandleVisibility','off');
    else
        use=warm; obsX=H; hh=grid_with_break(H(use),hc); tt=tref+zeros(size(hh));x=hh;
        order=[6 7 2];leg=[2 6 7];labels={'Piecewise','Exponential','Smooth cap'};
        xlim(a,[0 ceil(max(H(use))*2)/2]);xlabel(a,'Ice thickness (m)');
        title(a,sprintf('Warm ice (T > %.2f %sC; N = %d)',Tc,char(176),nnz(use)), ...
            'FontWeight','normal','Interpreter','none');
        label=sprintf('Curves at T = %.1f %sC',tref,char(176));
        xline(a,hc,'--','Color',[.78 .78 .78],'HandleVisibility','off');
    end
    scatter(a,obsX(use),Y(use),24,[.45 .45 .45],'filled','MarkerFaceAlpha',.65, ...
        'MarkerEdgeColor','none','HandleVisibility','off');
    for j=order
        width=1.55; if j==2,width=2.2;end
        handles(j)=plot(a,x,predict(pars(j,:),tt,hh,j-1,cfg),styles{j}, ...
            'Color',clr(j,:),'LineWidth',width);
    end
    ylim(a,yL);yticks(a,ceil(yL(1)/10)*10:10:floor(yL(2)/10)*10);
    if i==1,ylabel(a,'Ice density (kg m^{-3})');end
    text(a,.03,.95,label,'Units','normalized','FontSize',9, ...
        'VerticalAlignment','top','Interpreter','none');
    lg=legend(a,handles(leg),labels,'Orientation','horizontal','Box','off', ...
        'FontSize',8,'NumColumns',2);
    lg.Units='normalized';
    if i==1,lg.Position=[.105 .505 .36 .045];else,lg.Position=[.61 .505 .36 .045];end
    a.Position=pos(i,:);
end
linkaxes(ax(1:2),'y');
% Standard paired-dot comparison. No misleading truncated bars: the dots
% represent RMSE on a common linear scale, not a length measured from zero.
% Both metrics are evaluated on all 107 pack-ice cores, with identical
% all-ice training data and campaign folds. The full table retains other
% metrics, including equal-campaign weighting and descriptive AICc.
a=ax(3); yy=(1:height(A))';
for j=1:height(A)
    plot(a,[A.FitRMSE_kgm3(j),A.LOCORMSE_kgm3(j)],[j j],'-', ...
        'Color',[.75 .75 .75],'LineWidth',1.1,'HandleVisibility','off');
end
f=plot(a,A.FitRMSE_kgm3,yy,'o','MarkerSize',5.5,'Color',[.45 .45 .45], ...
    'MarkerFaceColor','w','LineStyle','none');
v=plot(a,A.LOCORMSE_kgm3,yy,'o','MarkerSize',5.5,'Color',[.14 .40 .65], ...
    'MarkerFaceColor',[.14 .40 .65],'LineStyle','none');
labels=["Original piecewise";"Piecewise refit";"Linear T";"Logistic T"; ...
    "Power T";"Exponential h";"Smooth cap h";"Combined smooth"];
set(a,'YDir','reverse','YTick',yy,'YTickLabel',cellstr(compose('%s (k=%d)',labels,A.NFitParameters)), ...
    'TickLabelInterpreter','none');
ylim(a,[.4 height(A)+.6]);xlim(a,[6 12.7]);xticks(a,6:12);
for j=1:height(A)
    text(a,A.LOCORMSE_kgm3(j)+.09,j,sprintf('%.2f',A.LOCORMSE_kgm3(j)), ...
        'VerticalAlignment','middle','FontSize',9,'Color',[.14 .40 .65]);
end
xlabel(a,'RMSE (kg m^{-3})');
title(a,sprintf('Model performance for Arctic Ocean ice (N = %d)',nnz(pack)), ...
    'FontWeight','normal','FontSize',10);
legend(a,[f v],{'Full fit','Campaign-withheld'},'Location','southeast','Box','off','FontSize',9);
% Move panel (c) letter to the left of the long category labels, aligned
% approximately with the left-hand upper panel letter.
lt=findobj(a,'Type','text','String','(c)');set(lt,'Position',[-.42 1.035 0]);
outFig=fullfile(root,'figures');if ~isfolder(outFig),mkdir(outFig);end
out=fullfile(outFig,'FigS10.png');
exportgraphics(fig,out,'Resolution',300);
fprintf('Saved single R18 comparison figure: %s\n',out);
end

function [p,nSuccess,bestFlag,bound]=fit_model(T,H,Y,m,active,base,lb,ub,opt,cfg)
% Deterministic multistart with identical scale starts across models.
% Width/exponent starts also vary for the extra-curvature alternatives.
if m==4,lb(6)=.25;end
best=Inf; p=nan(size(base)); nSuccess=0; bestFlag=NaN;
shapes=1; if ismember(m,[3 4 6 7]),shapes=1:2;end
for tc=[1.5 2.45 4]
    for hc=[1.4 2.1 3.2]
        for s=shapes
            start=base; start(4)=hc; start(5)=tc;
            if m==4,start(6)=s;else,start(6)=s-.5;end
            if s==2,start(7)=.45;end
            fun=@(q) predict(expand(q,base,active),T,H,m,cfg)-Y;
            [q,sse,~,flag]=lsqnonlin(fun,start(active),lb(active),ub(active),opt);
            if flag>0 && isfinite(sse) && all(isfinite(q))
                nSuccess=nSuccess+1;
                if sse<best,best=sse;p=expand(q,base,active);bestFlag=flag;end
            end
        end
    end
end
assert(nSuccess>0,'All multistart fits failed for model %d.',m);
% Report parameters near bounds, since these can indicate weak shape
% identifiability. The criterion is descriptive, not a convergence test.
keys=["ColdOrigin","WarmPlateau","WarmDeficit","Hscale","Tscale","Tshape","CapWidth"];
tol=1e-3*(ub-lb); lo=abs(p-lb)<=tol; hi=abs(p-ub)<=tol;
use=false(size(base)); use(active)=true; tags=[keys(lo&use)+"=lower",keys(hi&use)+"=upper"];
bound=strjoin(tags,"; "); if isempty(tags),bound="None";end
end

function p=expand(q,base,active)
p=base; p(active)=q;
end

function y=predict(p,T,h,m,cfg)
% Exactly the R01 cold branch; only the zero-thickness anchor is fitted.
rc=zeros(size(h)); q=h<=cfg.h_cold_peak;
rc(q)=p(1)+(cfg.rho_cold_peak-p(1)).*h(q)./cfg.h_cold_peak;
rc(~q)=cfg.rho_cold_peak+(cfg.rho_cold_high-cfg.rho_cold_peak).* ...
    (min(h(~q),cfg.h_cold_high)-cfg.h_cold_peak)./(cfg.h_cold_high-cfg.h_cold_peak);
x=max(-T,0);
switch m
    case 2, w=min(x./12.5,1);
    case {3,7}
        L=1./(1+exp(-(x-p(5))./p(6))); L0=1./(1+exp(p(5)./p(6)));
        w=(L-L0)./(1-L0);
    case 4, w=min(x./p(5),1).^p(6);
    otherwise, w=min(x./p(5),1);
end
w=max(0,min(w,1));
switch m
    case 5, f=exp(-log(20).*h./p(4));
    case {6,7}, f=softplus((p(4)-h)./p(7))./softplus(p(4)./p(7));
    otherwise, f=max(1-h./p(4),0);
end
rw=p(2)-p(3).*f;
y=w.*rc+(1-w).*rw;
end

function y=softplus(z)
y=max(z,0)+log1p(exp(-abs(z)));
end

function r=coefficient_row(model,withheld,N,p,m,active,ns,flag,bound)
% Inactive parameters are NaN; fixed linear Tscale is reported as 12.5.
z=nan(1,7);z(active)=p(active);if m==2,z(5)=12.5;end
r=table(model,withheld,N,z(1),z(2),z(3),z(4),z(5),z(6),z(7),ns,flag,string(bound), ...
    'VariableNames',{'Model','WithheldCampaign','NTrain','ColdOrigin_kgm3', ...
    'WarmPlateau_kgm3','WarmZeroThicknessDeficit_kgm3','Hscale_m','TscaleAbs_C', ...
    'Tshape','CapWidth_m','SuccessfulStarts','BestExitFlag','NearBounds'});
end

function x=grid_with_break(v,b)
x=linspace(min(v),max(v),350)';
if b>=min(v) && b<=max(v),x=sort(unique([x;b]));end
end
