function R19_snow_thickness_functional_forms_comparison
% R19: measured-snow / ice-thickness functional-form sensitivity.
% Run from revision/ after R02. No figures or existing outputs modified.
% Benchmark: exact R02 full and held-out predictions, checked against its
% saved coefficients. Alternatives use the same seven campaign folds.
% Requires Optimization Toolbox. All lengths are in metres.
root=fileparts(mfilename('fullpath'));
res=fullfile(root,'results');
assert(isfile(fullfile(res,'R02_core_predictions.csv')),'Run R02 first; R19 must be in revision/.');
P=readtable(fullfile(res,'R02_core_predictions.csv'),'TextType','string');
F=readtable(fullfile(res,'R02_fold_parameters.csv'),'TextType','string');
P=P(P.Model=="Thickness" & P.SnowProduct=="Measured" & P.Eligible==1,:);
F=F(F.Model=="Thickness" & F.SnowProduct=="Measured",:);
S=P.InputSnow_m; H=P.Thickness_m; Y=P.Observed_kgm3; C=P.CampaignGroup;
n=numel(Y); groups=unique(C); assert(n>0 && numel(groups)>1);
assert(all(isfinite([S H Y P.Fitted_kgm3 P.LOCO_kgm3]),'all') && all(S>=0 & H>0));
assert(numel(unique(P.InputRow))==n && all(F.Status=="OK"));
% p = [snow-free origin, snow-free plateau, upper snow scale,
%      snow-free thickness scale, snow-covered origin, snow shape, cap width].
% First five bounds match R02. Snow-covered branch is unchanged: anchors
% (1.1 m,911) and (3.5 m,908.5); only its origin is fitted.
lo=[830 890 .05 1.2 890 .1 .02];
hi=[900 915 .12 2.3 910 4 .8];
base=[857 908 .07 1.9 905 1 .15];
% Logistic uses a normalized sigmoid with midpoint at half the snow scale,
% asymptotically approaching one. Shape controls steepness; scale is not
% a literal breakpoint. Power uses a capped normalized snow fraction.
% Exponential h removes 95% of the density deficit at the thickness scale.
% Full-range linear uses max training snow (no held-out predictor leakage).
names=["Original piecewise";"Piecewise refit";"Full-range linear snow"; ...
    "Logistic snow";"Power snow";"Exponential h";"Smooth cap h";"Logistic snow + smooth cap h"];
ids=["Original";"Piecewise";"LinearSnow";"LogisticSnow";"PowerSnow";"ExponentialH";"SmoothCapH";"JointSmooth"];
active={1:5,1:5,[1 2 4 5],1:6,1:6,1:5,[1:5 7],1:7};
k=cellfun(@numel,active(:)); M=numel(k);
fit=nan(n,M); cv=fit; fit(:,1)=P.Fitted_kgm3; cv(:,1)=P.LOCO_kgm3;
coeff=table(); metrics=table(); campaignMetrics=table(); subgroupMetrics=table();
assert(exist('lsqnonlin','file')~=0,'Optimization Toolbox (lsqnonlin) required.');
opt=optimoptions('lsqnonlin','Display','off','MaxIterations',1000, ...
    'MaxFunctionEvaluations',5000,'FunctionTolerance',1e-10,'StepTolerance',1e-10,'OptimalityTolerance',1e-10);
fprintf('\nR19: measured snow and thickness; N=%d, %d campaigns.\n',n,numel(groups));
% Each iteration is a full fit or an identical R02 held-out fold.
for g=0:numel(groups)
    if g==0
        tr=true(n,1); te=tr; label="Full"; ix=F.Evaluation=="Fit";
    else
        te=C==groups(g); tr=~te; label=groups(g);
        ix=F.Evaluation=="LOCO" & F.WithheldGroup==label;
    end
    assert(nnz(ix)==1,'Missing or duplicate R02 fold: %s',label);
    q=F(ix,:); assert(q.NTrain==nnz(tr) && q.NTest==nnz(te) && q.SnowLow_m==0);
    orig=[q.P1 q.P2 q.SnowHigh_m q.P5 q.P6 1 .15];
    y0=predict(orig,S(te),H(te),2);
    if g==0, ref=fit(te,1); else, ref=cv(te,1); end
    assert(max(abs(y0-ref))<1e-7,'R02 benchmark equation mismatch: %s',label);
    coeff=[coeff;coefrow(names(1),label,nnz(tr),orig,active{1},NaN,NaN,"Saved R02")]; %#ok<AGROW>
    for j=2:M
        b=base; a=active{j};
        if j==3, b(3)=max(S(tr)); assert(b(3)>0); end
        [p,flag,nconv,bounds]=fitmodel(S(tr),H(tr),Y(tr),j,a,b,lo,hi,opt,orig);
        y=predict(p,S(te),H(te),j);
        if g==0, fit(te,j)=y; else, cv(te,j)=y; end
        coeff=[coeff;coefrow(names(j),label,nnz(tr),p,a,flag,nconv,bounds)]; %#ok<AGROW>
    end
    fprintf('  Completed %s (training %d, evaluation %d)\n',label,nnz(tr),nnz(te));
end
assert(all(isfinite(fit),'all') && all(isfinite(cv),'all'));
sst=sum((Y-mean(Y)).^2); rm=@(e)sqrt(mean(e.^2));
for j=1:M
    e=fit(:,j)-Y; v=cv(:,j)-Y; sse=sum(e.^2);
    bal=sqrt(mean(splitapply(@(x)mean(x.^2),v,findgroups(C))));
    K=k(j)+1; aicc=n*log(sse/n)+2*K+2*K*(K+1)/(n-K-1);
    if j==1, aicc=NaN; end % original optimizer not identical to refits
    metrics=[metrics;table(names(j),k(j),n,numel(groups),rm(e),1-sse/sst,rm(v), ...
        1-sum(v.^2)/sst,mean(v),mean(abs(v)),bal,rm(v)-rm(cv(:,1)-Y), ...
        rm(v)-rm(cv(:,2)-Y),aicc,'VariableNames',{'Model','NFitParameters','N','NCampaigns', ...
        'FitRMSE_kgm3','FitR2','LOCORMSE_kgm3','LOCOR2','LOCOBias_kgm3','LOCOMAE_kgm3', ...
        'EqualCampaignRMSE_kgm3','DeltaLOCOvsOriginal_kgm3','DeltaLOCOvsPiecewiseRefit_kgm3','AICc_iid'})]; %#ok<AGROW>
    for g=1:numel(groups)
        z=C==groups(g);
        campaignMetrics=[campaignMetrics;table(names(j),groups(g),nnz(z),rm(v(z)),mean(v(z)), ...
            'VariableNames',{'Model','Campaign','N','LOCORMSE_kgm3','LOCOBias_kgm3'})]; %#ok<AGROW>
    end
    % Report seasonal, thickness and ice-age performance from the same CV.
    hg=string(discretize(H,[0 .5 1 2 Inf],'categorical',{'<0.5','0.5-<1','1-<2','>=2'}));
    sg=string(discretize(S,[-Inf .02 .04 .08 Inf],'categorical',{'<0.02','0.02-<0.04','0.04-<0.08','>=0.08'}));
    keys={"Season",string(P.Season);"IceAge",string(P.IceAgeGroup);"Thickness",hg;"MeasuredSnow",sg};
    for a=1:size(keys,1)
        vals=keys{a,2}; lev=unique(vals);
        for b=1:numel(lev)
            z=vals==lev(b); if ~any(z),continue;end
            subgroupMetrics=[subgroupMetrics;table(names(j),keys{a,1},lev(b),nnz(z),rm(v(z)),mean(v(z)), ...
                'VariableNames',{'Model','Grouping','Group','N','LOCORMSE_kgm3','LOCOBias_kgm3'})]; %#ok<AGROW>
        end
    end
end
metrics.DeltaAICc_iid=metrics.AICc_iid-min(metrics.AICc_iid(2:end));
Q=P(:,{'InputRow','Dataset','CampaignGroup','Core','Season','IceAgeGroup','Thickness_m','InputSnow_m','Observed_kgm3'});
for j=1:M
    Q.(char("Fit_"+ids(j)))=fit(:,j); Q.(char("LOCO_"+ids(j)))=cv(:,j);
end
writetable(metrics,fullfile(res,'R19_functional_forms_metrics.csv'));
writetable(coeff,fullfile(res,'R19_functional_forms_coefficients.csv'));
writetable(campaignMetrics,fullfile(res,'R19_functional_forms_campaign_metrics.csv'));
writetable(subgroupMetrics,fullfile(res,'R19_functional_forms_subgroup_metrics.csv'));
writetable(Q,fullfile(res,'R19_functional_forms_predictions.csv'));
fprintf('\nMeasured snow + ice thickness: same observations and campaign folds for all models.\n');
disp(metrics(:,{'Model','NFitParameters','FitRMSE_kgm3','FitR2','LOCORMSE_kgm3','EqualCampaignRMSE_kgm3','DeltaLOCOvsPiecewiseRefit_kgm3','DeltaAICc_iid'}));
fprintf('\nOriginal model: campaign and subgroup LOCO results.\n');
disp(campaignMetrics(campaignMetrics.Model==names(1),:));
disp(subgroupMetrics(subgroupMetrics.Model==names(1),:));
fprintf('AICc is descriptive (iid errors); inspect campaign metrics and bound hits.\n');
fprintf('Saved five R19 CSVs in %s. No figures generated.\n',res);
end

function y=predict(p,s,h,j)
% Preserve R02 snow-covered density relationship exactly.
c=p(5)+(911-p(5))*h/1.1;
z=h>1.1; c(z)=911+(908.5-911)*(h(z)-1.1)/(3.5-1.1);
f=max(1-h/p(4),0);
if j==6
    f=exp(-log(20)*h/p(4));
elseif j==7 || j==8
    f=softplus((p(4)-h)/p(7))/softplus(p(4)/p(7));
end
warm=p(2)+(p(1)-p(2))*f;
w=min(max(s/p(3),0),1);
if j==4 || j==8
    % sigmoid normalized to zero at s=0 and one at infinite snow.
    steep=8*p(6); z0=1/(1+exp(steep/2));
    w=(1./(1+exp(-steep*(s/p(3)-.5)))-z0)/(1-z0);
elseif j==5
    w=w.^p(6);
end
y=(1-w).*warm+w.*c;
end

function y=softplus(x)
y=max(x,0)+log1p(exp(-abs(x)));
end

function [p,flag,nconv,bounds]=fitmodel(s,h,y,j,a,base,lo,hi,opt,orig)
% Deterministic multistart with a training-only R02 start and generic starts.
% Optimize scaled coordinates to avoid disparities in density/length units.
span=hi(a)-lo(a); unpack=@(u)expand(base,a,lo(a)+u(:)'.*span);
clip=@(v)min(max((v(a)-lo(a))./span,0),1);
stream=RandStream('mt19937ar','Seed',19);
starts=[clip(base);clip(orig);.5*ones(1,numel(a));rand(stream,30,numel(a))];
best=Inf; p=base; flag=NaN; nconv=0;
for i=1:size(starts,1)
    u=starts(i,:); fun=@(v)predict(unpack(v),s,h,j)-y;
    [v,c,~,f]=lsqnonlin(fun,u,zeros(size(u)),ones(size(u)),opt);
    nconv=nconv+(f>0);
    % Keep a finite start if solver stops at a worse point.
    r=fun(u); cs=sum(r.^2); if cs<c, v=u; c=cs; f=0; end
    if isfinite(c) && c<best, best=c; p=unpack(v); flag=f; end
end
assert(isfinite(best),'No valid fit for model %d',j);
if nconv==0, warning('No converged start for model %d',j); end
u=(p(a)-lo(a))./span; hit=a(u<1e-5 | u>1-1e-5);
if isempty(hit),bounds="None";else,bounds=strjoin(string(hit),',');end
end

function p=expand(p,a,v)
p(a)=v;
end

function Q=coefrow(name,fold,n,p,a,flag,nconv,bounds)
% Preserve fixed full-range linear snow scale for auditability.
if ~ismember(6,a),p(6)=NaN;end
if ~ismember(7,a),p(7)=NaN;end
Q=table(name,fold,n,p(1),p(2),p(3),p(4),p(5),p(6),p(7),flag,nconv,bounds, ...
    'VariableNames',{'Model','WithheldCampaign','NTrain','SnowFreeOrigin_kgm3','SnowFreePlateau_kgm3', ...
    'SnowScale_m','ThicknessScale_m','SnowCoveredOrigin_kgm3','SnowShape','CapWidth_m', ...
    'ExitFlag','NConvergedStarts','BoundHitParameterIndices'});
end
