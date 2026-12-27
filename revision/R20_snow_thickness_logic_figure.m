function R20_snow_thickness_logic_figure
% R20_SNOW_THICKNESS_LOGIC_FIGURE  Observational motivation for snow model.
% Place in revision/ and run after R01 and R02. Reads existing CSV results.
% Uses measured snow and the original R02 fit; no model recalibration.
% All observations are pack ice. Snow-free means exactly zero measured snow;
% snow-covered means snow >= fitted upper threshold (not necessarily cold).
% Intermediate snow observations are shown in a/d but excluded in b/c.
% Descriptive regressions below the fitted thickness breakpoint are not
% independent breakpoint estimates or evidence of causality.
% Only R20 files are written; R17-R19 and other outputs are untouched.
root=fileparts(mfilename('fullpath'));
res=fullfile(root,'results'); figs=fullfile(root,'figures');
assert(isfile(fullfile(res,'R02_core_predictions.csv')), ...
    'Place R20 in revision/ and run R02 first.');
P=readtable(fullfile(res,'R02_core_predictions.csv'),'TextType','string');
F=readtable(fullfile(res,'R02_fold_parameters.csv'),'TextType','string');
A=readtable(fullfile(res,'R01_full_fit_parameters.csv'));
P=P(P.Model=="Thickness" & P.SnowProduct=="Measured" & P.Eligible==1,:);
F=F(F.Model=="Thickness" & F.SnowProduct=="Measured" & F.Evaluation=="Fit",:);
assert(height(F)==1 && F.Status=="OK" && F.SnowLow_m==0 && height(A)==1);
S=P.InputSnow_m; H=P.Thickness_m; Y=P.Observed_kgm3;
assert(all(isfinite([S H Y P.Fitted_kgm3]),'all') && all(S>=0 & H>0));
assert(height(P)==F.NTrain && numel(unique(P.InputRow))==height(P));
assert(all(abs(S-P.MeasuredSnow_m)<1e-10),'Expected measured snow only.');
% Check correspondence to R01 pack ice, including density and thickness.
T=readtable(fullfile(res,'R01_core_predictions.csv'),'TextType','string');
T=T(T.Setting=="Pack ice",:);
[tf,ix]=ismember(P.InputRow,T.InputRow);
assert(all(tf) && height(T)==height(P),'R01/R02 pack-ice samples differ.');
assert(max(abs(H-T.Thickness_m(ix)))<1e-8 && ...
    max(abs(Y-T.Observed_kgm3(ix)))<1e-8,'R01/R02 core data differ.');
p=[F.P1 F.P2 F.SnowLow_m F.SnowHigh_m F.P5 F.P6];
assert(max(abs(predict_density(S,H,p)-P.Fitted_kgm3))<1e-7, ...
    'Copied R02 model does not reproduce the saved predictions.');
sc=p(4); hc=p(5); ht=A.WarmHcrit_m;
free=S==0; covered=S>=sc; trans=~free & ~covered;
thin=H<1; thick=H>=hc; below=H<hc;
assert(all([nnz(free) nnz(covered) nnz(thin) nnz(thick)]>0));
assert(hc>1,'Thin and thick groups overlap; review thickness grouping.');
hThin=median(H(thin)); hThick=median(H(thick));
% Descriptive group statistics. Use exact groups, not a low-snow proxy.
groups=["All";"Snow-free";"Transitional snow";"Snow-covered"; ...
    "Thin / snow-free";"Thin / transitional";"Thin / snow-covered"; ...
    "Thick / snow-free";"Thick / transitional";"Thick / snow-covered"; ...
    "Snow-free below hcrit";"Snow-covered below hcrit"];
masks={true(size(S));free;trans;covered;thin&free;thin&trans;thin&covered; ...
    thick&free;thick&trans;thick&covered;below&free;below&covered};
N=zeros(numel(groups),1); mu=nan(size(N)); sd=mu; lo=mu; hi=mu;
for k=1:numel(groups)
    q=masks{k}; N(k)=nnz(q);
    if N(k)>0
        mu(k)=mean(Y(q)); lo(k)=min(Y(q)); hi(k)=max(Y(q));
        if N(k)>1, sd(k)=std(Y(q)); end
    end
end
stats=table(groups,N,mu,sd,lo,hi,'VariableNames', ...
    {'Group','N','MeanDensity_kgm3','SD_kgm3','MinDensity_kgm3','MaxDensity_kgm3'});
% Ordinary least squares on observed densities below the *existing* hcrit.
% These slopes describe the raw observations; the model lines in b/c are
% the saved constrained fit, not the regressions reported here.
regimes=["Snow-free";"Snow-covered"];
rmasks={below&free;below&covered};
nr=zeros(2,1); slope=nan(2,1); intercept=slope; r2=slope; rmse=slope;
for k=1:2
    q=rmasks{k}; nr(k)=nnz(q);
    if nr(k)>=3 && numel(unique(H(q)))>=2
        b=polyfit(H(q),Y(q),1); yhat=polyval(b,H(q));
        slope(k)=b(1); intercept(k)=b(2);
        sst=sum((Y(q)-mean(Y(q))).^2);
        if sst>0, r2(k)=1-sum((Y(q)-yhat).^2)/sst; end
        rmse(k)=sqrt(mean((Y(q)-yhat).^2));
    end
end
slopes=table(regimes,nr,slope,intercept,r2,rmse,'VariableNames', ...
    {'Group','N','ObservedSlope_kgm3_per_m','Intercept_kgm3','R2','RMSE_kgm3'});
modelSlope=(p(2)-p(1))/hc;
summary=table(height(P),sc,hc,ht,hc-ht,abs(hc-ht),modelSlope, ...
    mu(4)-mu(2),mu(7)-mu(5),mu(10)-mu(8), ...
    'VariableNames',{'N','SnowThreshold_m','SnowHcrit_m','TemperatureHcrit_m', ...
    'SignedDifference_m','AbsoluteDifference_m','ModelSnowFreeSlope_kgm3_per_m', ...
    'CoveredMinusFree_kgm3','ThinCoveredMinusFree_kgm3','ThickCoveredMinusFree_kgm3'});

% Match R17 formatting and use the same density scale for all four panels.
blue=[.14 .40 .65]; orange=[.80 .32 .13]; grey=[.62 .62 .62]; black=[.13 .13 .13];
fig=figure('Color','w','Units','centimeters','Position',[2 2 22 17],'Renderer','opengl');
ax=gobjects(4,1);
pos=[.105 .58 .365 .325; .615 .58 .365 .325; ...
     .105 .105 .365 .325; .615 .105 .365 .325];
yL=[min(848,floor(min(Y)/10)*10-2) max(932,ceil(max(Y)/10)*10+2)];
xS=[-1 ceil(max(S)*100/5)*5]; xH=[0 ceil(max(H)*2)/2];
for k=1:4
    ax(k)=axes(fig,'Units','normalized','Position',pos(k,:));
    hold(ax(k),'on'); box(ax(k),'on');
    set(ax(k),'FontName','Arial','FontSize',10,'LineWidth',.8,'TickDir','out', ...
        'Layer','top','XGrid','off','YGrid','off');
    ylim(ax(k),yL); yticks(ax(k),ceil(yL(1)/10)*10:10:floor(yL(2)/10)*10);
end
% (a) Show every observation; no fitted curve and no jitter of zero snow.
a=ax(1);
xline(a,100*sc,'--','Color',grey,'LineWidth',1.1,'HandleVisibility','off');
points(a,100*S,Y,covered,blue); points(a,100*S,Y,trans,grey); points(a,100*S,Y,free,orange);
xlim(a,xS); xlabel(a,'Snow thickness (cm)'); ylabel(a,'Ice density (kg m^{-3})');
heading(a,'Snow thickness dependence','(a)');
text(a,.04,.05,sprintf('Snow-free: %.0f \\pm %.0f\nN = %d',mu(2),sd(2),N(2)), ...
    'Units','normalized','Color',orange,'FontSize',9,'VerticalAlignment','bottom');
text(a,.51,.05,sprintf('Snow-covered: %.0f \\pm %.0f\nN = %d',mu(4),sd(4),N(4)), ...
    'Units','normalized','Color',blue,'FontSize',9,'VerticalAlignment','bottom');
text(a,.50,.96,sprintf('Transition: N = %d (grey)',N(3)), ...
    'Units','normalized','FontSize',8.5,'Color',grey,'VerticalAlignment','top');
text(a,100*sc+.45,yL(2)-8,sprintf('%.1f cm',100*sc), ...
    'Color',black,'FontSize',9,'VerticalAlignment','top');
% (b) All snow-covered points share the same model branch.
a=ax(2); hh=curve_grid(H(covered),[1.1;hc]);
plot(a,hh,predict_density(sc+zeros(size(hh)),hh,p),'-','Color',blue,'LineWidth',2,'HandleVisibility','off');
points(a,H,Y,covered,blue); xlim(a,xH); xlabel(a,'Ice thickness (m)');
heading(a,'Thickness dependence in snow-covered ice','(b)');
text(a,.03,.05,sprintf('N = %d; h_s \\geq %.0f cm',N(4),100*sc), ...
    'Units','normalized','FontSize',9,'VerticalAlignment','bottom');
% (c) All snow-free points share the same model branch. The breakpoint is
% taken from R02, not fitted to these points in this diagnostic.
a=ax(3); hh=curve_grid(H(free),hc);
xline(a,hc,'--','Color',grey,'LineWidth',1.1,'HandleVisibility','off');
plot(a,hh,predict_density(zeros(size(hh)),hh,p),'-','Color',orange,'LineWidth',2,'HandleVisibility','off');
points(a,H,Y,free,orange); xlim(a,xH); xlabel(a,'Ice thickness (m)'); ylabel(a,'Ice density (kg m^{-3})');
heading(a,'Thickness dependence in snow-free ice','(c)');
text(a,.03,.96,sprintf('N = %d; h_s = 0',N(2)), ...
    'Units','normalized','FontSize',9,'VerticalAlignment','top');
text(a,.97,.96,sprintf('h_c = %.2f m',hc),'Units','normalized','FontSize',9, ...
    'HorizontalAlignment','right','VerticalAlignment','top');
text(a,.03,.05,sprintf('Model slope: %.1f kg m^{-3} per m',modelSlope), ...
    'Units','normalized','FontSize',9,'VerticalAlignment','bottom');
% (d) Thin/thick contrast. Each model curve uses the median thickness of
% its displayed group and spans only its observed snow range.
a=ax(4); ssThin=curve_grid(S(thin),sc); ssThick=curve_grid(S(thick),sc);
xline(a,100*sc,'--','Color',grey,'LineWidth',1.1,'HandleVisibility','off');
points(a,100*S,Y,thin,orange); points(a,100*S,Y,thick,blue);
l1=plot(a,100*ssThin,predict_density(ssThin,hThin+zeros(size(ssThin)),p),'-','Color',orange,'LineWidth',2);
l2=plot(a,100*ssThick,predict_density(ssThick,hThick+zeros(size(ssThick)),p),'-','Color',blue,'LineWidth',2);
xlim(a,xS); xlabel(a,'Snow thickness (cm)'); heading(a,'Snow–thickness interaction','(d)');
legend(a,[l1 l2],{sprintf('h < 1 m (N = %d; line: %.2f m)',nnz(thin),hThin), ...
    sprintf('h \\geq %.2f m (N = %d; line: %.2f m)',hc,nnz(thick),hThick)}, ...
    'Location','southwest','Box','off','FontSize',8.5);
linkaxes(ax,'y');
if ~isfolder(figs),mkdir(figs);end
out=fullfile(figs,'R20_snow_thickness_logic.png'); exportgraphics(fig,out,'Resolution',300);
writetable(stats,fullfile(res,'R20_snow_thickness_logic_statistics.csv'));
writetable(slopes,fullfile(res,'R20_snow_thickness_logic_slopes.csv'));
writetable(summary,fullfile(res,'R20_snow_thickness_logic_summary.csv'));
fprintf('\nR20: observational motivation for the existing measured-snow model\n');
fprintf('N = %d; snow-free = %d; transitional = %d; snow-covered = %d\n',height(P),nnz(free),nnz(trans),nnz(covered));
fprintf('Snow threshold = %.2f cm; snow hcrit = %.4f m; temperature hcrit = %.4f m\n',100*sc,hc,ht);
fprintf('Absolute difference = %.2f cm (fits use overlapping but different calibration samples).\n',100*abs(hc-ht));
fprintf('Model snow-free slope = %.3f kg m^-3 per m below hcrit.\n',modelSlope);
fprintf('Panel d: thin N=%d; thick N=%d; intermediate omitted N=%d.\n',nnz(thin),nnz(thick),nnz(~thin & ~thick));
disp(stats); disp(slopes); disp(summary);
fprintf('Raw slopes and contrasts are descriptive, not independent validation.\nSaved %s\n',out);
end

function y=predict_density(s,h,p)
% Exact R02 hi_rho_model, with the original prescribed covered-ice anchors.
free=p(1)+(p(2)-p(1)).*min(max(h./p(5),0),1);
covered=p(6)+(911-p(6)).*h./1.1;
z=h>1.1; covered(z)=911+(908.5-911).*(h(z)-1.1)./(3.5-1.1);
w=min(max((s-p(3))./max(p(4)-p(3),1e-6),0),1);
y=(1-w).*free+w.*covered;
end

function points(a,x,y,q,c)
scatter(a,x(q),y(q),23,c,'o','filled','MarkerFaceAlpha',.64, ...
    'MarkerEdgeColor','none','HandleVisibility','off');
end

function heading(a,s,label)
title(a,s,'FontWeight','normal','FontSize',10,'Interpreter','none');
text(a,-.145,1.035,label,'Units','normalized','FontName','Arial','FontSize',10, ...
    'FontWeight','normal','HorizontalAlignment','left','VerticalAlignment','bottom', ...
    'Clipping','off','Interpreter','none');
end

function g=curve_grid(x,knots)
g=linspace(min(x),max(x),250)'; knots=knots(:);
g=sort(unique([g;knots(knots>=min(x) & knots<=max(x))]));
end
