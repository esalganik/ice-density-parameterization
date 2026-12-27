function make_figureS11_temperature_thickness_diagnostics
% R01b  Response to GRL reviewer 1, comment 1.2.
% Plot actual observations and existing leave-one-campaign-out predictions.
% Additional predictor-ablation fits use the identical R01 campaign folds.
% No synthetic observations or changes to original files.
% All 117 R01 cores, including N-ICE2015, are evaluated.
% The alternative transition test reproduces the common-branch model and
% bounds of scripts/checks/check_functional_forms.m, with all campaigns
% withheld once (including N-ICE2015). This test is conditional on fixed
% cold-branch anchors and warm thickness cap; not a refit of the manuscript
% density model. Seasonal and thickness panels use pack ice only.
% Campaign is not equivalent to geographical region. The correlation is
% descriptive, not a demonstration of causal independence.

repoRoot=fileparts(fileparts(fileparts(mfilename('fullpath'))));
root=repoRoot;
fn = fullfile(root,'data','processed','R01_cross_validation.mat');
assert(isfile(fn),'Run R01_cross_validation first: missing %s',fn);
S = load(fn,'P','cfg'); P = S.P; cfg=S.cfg;
Pall=P;
assert(all(isfinite(Pall.LOCO_kgm3)),'All R01 folds must be valid.');
A=ablation(Pall,cfg);
required = ["Temperature_C","Thickness_m","Observed_kgm3","LOCO_kgm3", ...
    "IceAgeGroup","Setting","CampaignGroup","Season"];
assert(all(ismember(required,string(P.Properties.VariableNames))), ...
    'R01 prediction table does not have the expected columns.');
ok = isfinite(P.Temperature_C) & isfinite(P.Thickness_m) & ...
    isfinite(P.Observed_kgm3) & isfinite(P.LOCO_kgm3);
if any(~ok), warning('%d records lack valid LOCO predictions and are excluded.',nnz(~ok)); end
P = P(ok,:);
% Keep every valid held-out prediction, including the singleton campaign.
A=A(ok,:); assert(height(P)>1,'Too few valid observations.');
assert(all(ok),'R01 has invalid predictions; resolve before comparing models.');
T = P.Temperature_C; H = P.Thickness_m; Y = P.Observed_kgm3;
Yhat = P.LOCO_kgm3; E = Yhat-Y;
pack = string(P.Setting)=="Pack ice";
old = string(P.IceAgeGroup)=="SYI/MYI";
C = string(P.CampaignGroup); season = string(P.Season);
assert(all(ismember(string(P.IceAgeGroup),["FYI","SYI/MYI"])), ...
    'Unexpected ice-age labels.');
% Color and marker conventions used consistently across individual panels.
colors = [0.12 0.39 0.65; 0.76 0.34 0.14; 0.42 0.42 0.42];
mask = {pack & ~old,pack & old,~pack};
marks = {'o','s','^'}; names = {'Arctic Ocean FYI','Arctic Ocean SYI/MYI','Svalbard coastal FYI'};
assert(all(~old(~pack)),'Unexpected old-ice landfast records.');

% Explicit positions keep all six plot boxes aligned. No axes-dependent
% external legends or square-axis resizing that would disturb the layout.
fig = figure('Color','w','Units','centimeters','Position',[2 2 23 26], ...
    'Renderer','opengl');
ax = gobjects(6,1);
left = [.14 .65]; bottom = [.700 .400 .095];
for k=1:6
    col=mod(k-1,2)+1; row=floor((k-1)/2)+1;
    ax(k)=axes(fig,'Units','normalized','Position',[left(col) bottom(row) .32 .205]);
    hold(ax(k),'on'); box(ax(k),'off');
    set(ax(k),'FontName','Arial','FontSize',10,'LineWidth',.8, ...
        'TickDir','out','Layer','top','XGrid','off','YGrid','off', ...
        'TickLength',[.015 .015]);
end

% (a) Alternative transition functions: all campaigns, identical folds.
% The fixed common branches and bounds reproduce the prior functional-form
% sensitivity test, not the full R01 model. No approximate values plotted.
a=ax(1); [formRMSE,formNames,formPred]=transition_cv(P);
b=barh(a,1:4,formRMSE,.57,'FaceColor','flat','EdgeColor','none');
b.CData=[.65 .65 .65;.12 .39 .65;.65 .65 .65;.65 .65 .65];
set(a,'YDir','reverse'); yticks(a,1:4); yticklabels(a,formNames);
xlim(a,[0 max(formRMSE)*1.25]); ylim(a,[.5 4.5]);
xlabel(a,'Conditional LOCO RMSE (kg m^{-3})');
for j=1:4,text(a,formRMSE(j)+.15,j,sprintf('%.2f',formRMSE(j)),'FontSize',10);end
% Shared ice-type legend (dummy handles only, no synthetic observations).
hh=points(a,NaN(size(T)),NaN(size(T)),mask,colors,marks);
lg=legend(a,hh,names,'Orientation','horizontal','FontSize',10,'Box','off');
lg.Units='normalized'; lg.Position=[.20 .955 .60 .030];
% Descriptive correlations: calculated for all valid cores and reported in panel (b).
r=corrcoef(T,H); [g,~]=findgroups(string(P.Dataset));
tm=splitapply(@mean,T,g); hm=splitapply(@mean,H,g);
rw=corrcoef(T-tm(g),H-hm(g));
fprintf('Pooled r = %.4f; within-dataset r = %.4f\n',r(1,2),rw(1,2));

% (b) Predictor ablation: identical training/test campaigns and evaluation rows.
a=ax(2); err=A-Y; rms=sqrt(mean(err.^2,1));
modelNames=["Temperature only";"Thickness only";"Temperature + thickness";"Temperature + thickness + age"];
b=barh(a,1:4,rms,.57,'FaceColor','flat','EdgeColor','none');
b.CData=[.65 .65 .65;.65 .65 .65;.12 .39 .65;.76 .34 .14];
set(a,'YDir','reverse'); yticks(a,1:4); yticklabels(a,{'T only','h only','T + h','T + h + age'});
xlim(a,[0 max(rms)*1.24]); ylim(a,[.5 4.5]); xlabel(a,'LOCO RMSE (kg m^{-3})');
for j=1:4, text(a,rms(j)+.15,j,sprintf('%.2f',rms(j)),'FontSize',9); end
text(a,0.5,1.025,sprintf('Pooled r = %+.2f; within-dataset r = %+.2f',r(1,2),rw(1,2)), ...
    'Units','normalized','HorizontalAlignment','center','VerticalAlignment','bottom', ...
    'FontSize',8.5,'Clipping','off');
r2=1-sum(E.^2)/sum((Y-mean(Y)).^2);
% (c) Matched seasonal means (pack ice only). No paired spaghetti lines.
a=ax(3); seasons=["SON","DJF","MAM","JJA"];
mu=nan(4,2); n=zeros(4,1);
for k=1:4
    q=pack & season==seasons(k); n(k)=nnz(q);
    if n(k)>0, mu(k,:)=[mean(Y(q)),mean(Yhat(q))]; end
end
h1=plot(a,1:4,mu(:,1),'o-','Color',[.12 .39 .65], ...
    'MarkerFaceColor',[.12 .39 .65],'LineWidth',1.8,'MarkerSize',5);
h2=plot(a,1:4,mu(:,2),'s--','Color',[.15 .15 .15], ...
    'MarkerFaceColor','w','LineWidth',1.6,'MarkerSize',5);
xlim(a,[.65 4.35]); xticks(a,1:4); xticklabels(a,compose('%s (%d)',seasons(:),n));
ylim(a,[floor(min(mu(:))/5)*5-5 ceil(max(mu(:))/5)*5+2]);
ylabel(a,'Mean density (kg m^{-3})'); xlabel(a,'Season (Arctic Ocean; N)');
legend(a,[h1 h2],{'Observed','LOCO'},'Location','southwest', ...
    'Orientation','horizontal','Box','off','FontSize',9);

% (d) Campaign residuals, individual points and campaign mean. No confidence
% intervals: cores may be correlated and some groups have N=1 or 2.
a=ax(4); order=["MOSAiC","Nansen Legacy","SUDARCO","CONTRASTS", ...
    "GoNorth","N-ICE2015","Svalbard","CIRFA22"];
assert(all(ismember(unique(C),order)),'Unexpected campaign group.');
order=order(ismember(order,C));
xline(a,0,'--','Color',[.5 .5 .5],'HandleVisibility','off');
labels=strings(numel(order),1);
for k=1:numel(order)
    q=find(C==order(k)); labels(k)=sprintf('%s (%d)',order(k),numel(q));
    % Deterministic vertical jitter for legibility only.
    yy=k+zeros(numel(q),1); if numel(q)>1, yy=k+linspace(-.20,.20,numel(q))'; end
    for m=1:3
        take=mask{m}(q);
        scatter(a,E(q(take)),yy(take),20,colors(m,:),marks{m},'filled', ...
            'MarkerFaceAlpha',.65,'HandleVisibility','off');
    end
    plot(a,mean(E(q)),k,'kd','MarkerFaceColor','w','MarkerSize',6, ...
        'LineWidth',1.2,'HandleVisibility','off');
end
yticks(a,1:numel(order)); yticklabels(a,labels); ylim(a,[.5 numel(order)+.5]);
set(a,'YDir','reverse'); xlabel(a,'LOCO residual (kg m^{-3})');


% (e) Ice-age residuals within cold/warm regimes (pack ice only).
% Fixed -2.5 C grouping is descriptive; fold-specific model thresholds vary.
a=ax(5); yline(a,0,'--','Color',[.55 .55 .55]);
reslim=max(10,ceil(max(abs(E))/5)*5);
regime={T< -2.5,T>=-2.5}; labels=strings(4,1);
for j=1:2
    for k=1:2
        pos=(j-1)*2+k; q=find(mask{k} & regime{j});
        name=["FYI","SYI/MYI"]; labels(pos)=name(k)+" ("+numel(q)+")";
        if isempty(q), continue, end
        jitter=zeros(size(q)); if numel(q)>1, jitter=linspace(-.16,.16,numel(q))'; end
        scatter(a,pos+jitter,E(q),23,colors(k,:),marks{k},'filled','MarkerFaceAlpha',.75);
        plot(a,pos,mean(E(q)),'kd','MarkerFaceColor','w','MarkerSize',6,'LineWidth',1.2);
    end
end
xlim(a,[.5 4.5]); ylim(a,[-reslim reslim]); xticks(a,1:4); xticklabels(a,labels);
xline(a,2.5,':','Color',[.7 .7 .7]);
text(a,.25,1.015,'Cold (T < -2.5 °C)','Units','normalized', ...
    'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',8,'Clipping','off');
text(a,.75,1.015,'Warmer (T >= -2.5 °C)','Units','normalized', ...
    'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',8,'Clipping','off');
ylabel(a,'LOCO residual (kg m^{-3})'); xlabel(a,'Arctic Ocean; diamonds = means');
xlim(ax(4),[-reslim reslim]);

% (f) Thickness-class residuals (pack ice), with individual points and means.
% The exact same bins as in R01. Do not mix spring landfast ice with pack ice.
a=ax(6); yline(a,0,'--','Color',[.55 .55 .55],'HandleVisibility','off');
bins=[0 .5 1 2 Inf]; lab=["<0.5","0.5-<1","1-<2",">=2"]; labs=strings(4,1);
for j=1:4
    q=find(pack & H>=bins(j) & H<bins(j+1));
    labs(j)=lab(j)+" ("+numel(q)+")";
    if isempty(q),continue,end
    jitter=zeros(size(q)); if numel(q)>1,jitter=linspace(-.20,.20,numel(q))';end
    for k=1:2
        use=mask{k}(q);
        scatter(a,j+jitter(use),E(q(use)),23,colors(k,:),marks{k},'filled','MarkerFaceAlpha',.75);
    end
    plot(a,j,mean(E(q)),'kd','MarkerFaceColor','w','MarkerSize',6,'LineWidth',1.2);
end
xlim(a,[.5 4.5]);ylim(a,[-reslim reslim]);xticks(a,1:4);xticklabels(a,labs);
ylabel(a,'LOCO residual (kg m^{-3})');xlabel(a,'Ice thickness (m); Arctic Ocean');
panelTitles={'Alternative transitions','Predictor ablation','Seasonal density', ...
 'Campaign residuals','Ice age within thermal regimes','Thickness residuals'};
for k=1:6
    titleY=1.055;
    if ismember(k,[1 2 5 6]), titleY=1.13; end
    text(ax(k),0,titleY,sprintf('(%c) %s',char(96+k),panelTitles{k}), ...
        'Units','normalized','FontSize',11,'FontWeight','bold','VerticalAlignment','bottom','Clipping','off');
end
% Same plot areas; leave enough room for both sets of categorical labels.
for k=1:6
    col=mod(k-1,2)+1; row=floor((k-1)/2)+1;
    ax(k).Position=[left(col) bottom(row) .32 .205];
end
out=fullfile(root,'figures'); if ~isfolder(out), mkdir(out); end
results=fullfile(root,'results'); if ~isfolder(results), mkdir(results); end
metrics=table(modelNames,repmat(height(P),4,1),rms',mean(err,1)', ...
    'VariableNames',{'Model','N','LOCO_RMSE_kgm3','Bias_kgm3'});
disp(metrics); writetable(metrics,fullfile(results,'R01b_predictor_ablation.csv'));
formMetrics=table(formNames(:),repmat(height(P),4,1),formRMSE(:), ...
 'VariableNames',{'Transition','N','Conditional_LOCO_RMSE_kgm3'});
disp(formMetrics); writetable(formMetrics,fullfile(results,'R01b_functional_forms.csv'));
writetable(table(P.InputRow,P.CampaignGroup,Y,formPred(:,1),formPred(:,2),formPred(:,3),formPred(:,4), ...
 'VariableNames',{'InputRow','CampaignGroup','Observed_kgm3','Linear','Piecewise','Logistic','Power'}), ...
 fullfile(results,'R01b_functional_forms_predictions.csv'));
if ~isfolder(fullfile(repoRoot,'figures')), mkdir(fullfile(repoRoot,'figures')); end
base=fullfile(repoRoot,'figures','FigS11');
exportgraphics(fig,[base '.png'],'Resolution',400);
fprintf('R01b: N=%d; original LOCO RMSE %.3f; R2 %.3f\n',height(P),sqrt(mean(E.^2)),r2);
fprintf('Saved %s.png\n',base);
end

function A=ablation(P,cfg)
% Reduced models are flexible two-regime regressions with training-only
% breakpoint selection. Full model uses the exact saved R01 predictions.
% Age extension jointly fits an additive SYI/MYI offset and warm slope
% within the original grid and fixed cold-branch anchor constraints.
T=P.Temperature_C; H=P.Thickness_m; Y=P.Observed_kgm3;
old=double(string(P.IceAgeGroup)=="SYI/MYI"); C=string(P.CampaignGroup);
A=nan(height(P),4); A(:,3)=P.LOCO_kgm3;
for g=unique(C)'
    tr=C~=g; te=~tr;
    A(te,1)=reduced(T(tr),Y(tr),T(te),cfg.Tcrit_grid,true);
    A(te,2)=reduced(H(tr),Y(tr),H(te),cfg.hcrit_warm_grid,false);
    A(te,4)=agefit(T(tr),H(tr),Y(tr),old(tr),T(te),H(te),old(te),cfg);
end
assert(all(isfinite(A(:))),'Nonfinite ablation prediction.');
end

function pred=reduced(x,y,z,grid,isTemp)
% Temperature: linear transition to constant cold plateau.
% Thickness: continuous linear spline with two slopes, including plateau
% as a special case. Breakpoints selected exclusively in training folds.
best=Inf; pred=nan(size(z));
for c=grid
    if isTemp
        X=[ones(size(x)),max(0,x-c)]; Z=[ones(size(z)),max(0,z-c)];
    else
        X=[ones(size(x)),min(x,c),max(0,x-c)]; Z=[ones(size(z)),min(z,c),max(0,z-c)];
    end
    if rank(X)<size(X,2), continue, end
    b=X\y; loss=sum((X*b-y).^2);
    if loss<best, best=loss; pred=Z*b; end
end
end

function pred=agefit(T,H,Y,old,t,h,o,cfg)
best=Inf; pred=nan(size(t));
for tc=cfg.Tcrit_grid
    if nnz(T<=tc)<cfg.min_n_cold || nnz(T>tc)<cfg.min_n_warm, continue, end
    w=max(0,min(1,T/tc)); v=max(0,min(1,t/tc));
    for hc=cfg.hcrit_warm_grid
        X=(1-w).*(min(H,hc)-hc); Z=(1-v).*(min(h,hc)-hc);
        B=[X old]; if rank(B)<2, continue, end
        for r0=cfg.rho_cold_0_grid
            cold=cold_branch_density(H,r0,cfg.h_cold_peak,cfg.rho_cold_peak,cfg.h_cold_high,cfg.rho_cold_high);
            coldTest=cold_branch_density(h,r0,cfg.h_cold_peak,cfg.rho_cold_peak,cfg.h_cold_high,cfg.rho_cold_high);
            for rp=cfg.rho_warm_plateau_grid
                base=w.*cold+(1-w)*rp;
                b=B\(Y-base);
                if b(1)<0, b=[0;old\(Y-base)]; end
                loss=sum((base+B*b-Y).^2);
                if loss<best
                    best=loss; pred=v.*coldTest+(1-v)*rp+[Z o]*b;
                end
            end
        end
    end
end
end

function h=points(a,x,y,mask,colors,marks)
h=gobjects(1,3);
for j=1:3
    q=mask{j};
    h(j)=scatter(a,x(q),y(q),23,colors(j,:),marks{j},'filled', ...
        'MarkerFaceAlpha',.80,'MarkerEdgeColor','none');
end
end

function rhoCold = cold_branch_density(h,rho_cold_0,h_cold_peak,rho_cold_peak,h_cold_high,rho_cold_high)

% Piecewise-linear cold-regime density parameterization.
% Density increases to a maximum at h_cold_peak and then decreases
% gradually toward h_cold_high.
rhoCold = nan(size(h));

idx1 = h <= h_cold_peak;
rhoCold(idx1) = rho_cold_0 + ...
    (rho_cold_peak - rho_cold_0).*h(idx1)./h_cold_peak;

idx2 = h > h_cold_peak;
rhoCold(idx2) = rho_cold_peak + ...
    (rho_cold_high - rho_cold_peak).* ...
    (min(h(idx2),h_cold_high) - h_cold_peak)./(h_cold_high - h_cold_peak);
end



function [rmse,names,pred]=transition_cv(P)
% Exact common-branch functional forms and solver settings from the prior
% check_functional_forms.m. Here N-ICE2015 is also evaluated out of fold.
assert(exist('lsqnonlin','file')~=0,'Functional-form comparison requires Optimization Toolbox (lsqnonlin).');
h=P.Thickness_m; T=P.Temperature_C; y=P.Observed_kgm3; C=string(P.CampaignGroup);
names=["Linear";"Piecewise";"Logistic";"Power"];
p0={[843 26],[843 26 2.5],[843 26 2.5 .5],[843 26 2.5 1]};
lb={[800 0],[800 0 .5],[800 0 .5 .1],[800 0 .5 .25]};
ub={[930 60],[930 60 8],[930 60 8 4],[930 60 8 4]};
opt=optimoptions('lsqnonlin','Display','off','MaxFunctionEvaluations',5000,'MaxIterations',1000);
pred=nan(height(P),4);
for g=unique(C)'
    te=C==g; tr=~te;
    for m=1:4
        [p,~,~,flag]=lsqnonlin(@(p) transition_prediction(p,h(tr),T(tr),m)-y(tr),p0{m},lb{m},ub{m},opt);
        assert(flag>0,'Functional-form solver failed for %s / %s (exit %d).',g,names(m),flag);
        pred(te,m)=transition_prediction(p,h(te),T(te),m);
    end
end
assert(all(isfinite(pred(:))),'Incomplete transition LOCO results.');
rmse=sqrt(mean((pred-y).^2,1));
end

function y=transition_prediction(p,h,T,m)
rw=p(1)+p(2).*min(h,2.1);
rc=906+5.*min(h./1.1,1)-max(h-1.1,0);
x=max(-T,0);
switch m
 case 1, w=min(x./12.5,1);
 case 2, w=min(x./p(3),1);
 case 3, L=1./(1+exp(-(x-p(3))./p(4))); L0=1./(1+exp(p(3)./p(4))); w=(L-L0)./(1-L0);
 case 4, w=min(x./p(3),1).^p(4);
end
w=min(max(w,0),1); y=w.*rc+(1-w).*rw;
end
