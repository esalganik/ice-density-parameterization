function R17_piecewise_logic_figure
% R17_PIECEWISE_LOGIC_FIGURE  Visual motivation for the temperature model.
% Run after R01_cross_validation (or run_all). Uses the same valid measured
% densities and existing full-fit coefficients as the manuscript model.
% Plot Arctic pack ice only; retain the existing all-ice calibration.
% No new calibration, bootstrap, external data or changes to existing files.
% The temperature transition is continuous, not a discontinuous density drop.
% The fitted thickness scale is empirical, not an ice-age classification.

root = fileparts(mfilename('fullpath'));
fn = fullfile(root,'data','R01_cross_validation.mat');
assert(isfile(fn),'Run R01_cross_validation first: missing %s',fn);
S = load(fn,'P','pFull','cfg');
P = S.P; p = S.pFull; cfg = S.cfg;
T = P.Temperature_C; H = P.Thickness_m; Y = P.Observed_kgm3;
landfast = string(P.Setting)=="Svalbard landfast";
assert(all(isfinite(T) & isfinite(H) & isfinite(Y) & T<0 & H>0), ...
    'Invalid R01 observations. Regenerate R01 before making this figure.');
assert(all(isfinite(p)) && numel(p)==5,'Unexpected R01 model coefficients.');
% Confirm the copied prediction equations reproduce the saved full fit.
assert(max(abs(predict_density(T,H,p,cfg)-P.Fitted_kgm3))<1e-8, ...
    'R17 prediction differs from R01; check the model equations.');

% Restrict all plots and descriptive statistics to pack ice after checking
% the saved full-fit predictions. The model coefficients remain unchanged.
assert(nnz(landfast)==19 && nnz(~landfast)==107, ...
    'Unexpected sample composition in R01 output.');
T=T(~landfast); H=H(~landfast); Y=Y(~landfast);

Tc = p(1); hc = p(4);
cold = T<=Tc; warm = T>Tc;
% Deliberately contrast clearly thin ice with the fitted warm plateau range.
% Intermediate thicknesses remain in panels a-c; only panel d omits them.
thin = H<1; thick = H>=hc;
assert(any(cold) && any(warm) && any(thin) && any(thick), ...
    'Empty comparison group. Check the input data.');
hThin = median(H(thin)); hThick = median(H(thick));
Tw = median(T(warm));

% Descriptive statistics, not uncertainty estimates or independent tests.
groups = ["All";"Cold";"Warm";"Thin / cold";"Thin / warm"; ...
          "Thick / cold";"Thick / warm"];
masks = {true(size(T));cold;warm;thin&cold;thin&warm;thick&cold;thick&warm};
N = zeros(numel(groups),1); mu = nan(size(N)); sd=mu; lo=mu; hi=mu;
for k=1:numel(groups)
    q=masks{k}; N(k)=nnz(q);
    if N(k)>0
        mu(k)=mean(Y(q)); lo(k)=min(Y(q)); hi(k)=max(Y(q));
        if N(k)>1, sd(k)=std(Y(q)); end
    end
end
stats = table(groups,N,mu,sd,lo,hi,'VariableNames', ...
    {'Group','N','MeanDensity_kgm3','SD_kgm3','MinDensity_kgm3','MaxDensity_kgm3'});

% Compact 2-by-2 figure with identical density scales in all panels and
% identical thickness scales in b/c. All observations shown in panel a.
blue=[.14 .40 .65]; orange=[.80 .32 .13];
black=[.13 .13 .13]; light=[.65 .65 .65];
fig=figure('Color','w','Units','centimeters','Position',[2 2 22 17], ...
    'Renderer','opengl');
ax=gobjects(4,1);
pos=[.105 .58 .365 .325; .615 .58 .365 .325; ...
     .105 .105 .365 .325; .615 .105 .365 .325];
yL=[min(848,floor(min(Y)/10)*10-2) max(932,ceil(max(Y)/10)*10+2)];
xT=[floor(min(T)) 0]; xH=[0 ceil(max(H)*2)/2];
for k=1:4
    ax(k)=axes(fig,'Units','normalized','Position',pos(k,:));
    hold(ax(k),'on'); box(ax(k),'on');
    set(ax(k),'FontName','Arial','FontSize',10,'LineWidth',.8, ...
        'TickDir','out','Layer','top','XGrid','off','YGrid','off');
    ylim(ax(k),yL); yticks(ax(k),ceil(yL(1)/10)*10:10:floor(yL(2)/10)*10);
end

% (a) Observational motivation for temperature transition. No fitted curve:
% the reader sees the raw density distribution before seeing the model.
a=ax(1);
xline(a,Tc,'--','Color',light,'LineWidth',1.1,'HandleVisibility','off');
points(a,T,Y,cold,blue); points(a,T,Y,warm,orange);
xlim(a,xT); xlabel(a,'Ice temperature (\circC)');
ylabel(a,'Ice density (kg m^{-3})');
heading(a,'Temperature dependence','(a)');
text(a,.03,.05,sprintf('Cold: %d \\pm %d\nN = %d',round(mean(Y(cold))),round(std(Y(cold))),nnz(cold)),'Units','normalized', ...
    'Color',blue,'FontSize',9,'VerticalAlignment','bottom');
text(a,.49,.05,sprintf('Warm: %d \\pm %d\nN = %d',round(mean(Y(warm))),round(std(Y(warm))),nnz(warm)),'Units','normalized', ...
    'Color',orange,'FontSize',9,'HorizontalAlignment','left','VerticalAlignment','bottom');
text(a,Tc-.18,yL(2)-2,sprintf('%.2f \\circC',Tc),'HorizontalAlignment','right', ...
    'VerticalAlignment','top','FontSize',9,'Color',black);

% (b) Cold branch. The line is exactly the existing calibrated branch,
% including prescribed anchors, rather than a new fit to the cold subset.
a=ax(2); hh=linspace(min(H(cold)),max(H(cold)),250)';
plot(a,hh,predict_density(Tc+zeros(size(hh)),hh,p,cfg),'-','Color',blue, ...
    'LineWidth',2,'HandleVisibility','off');
points(a,H,Y,cold,blue);
xlim(a,xH); xlabel(a,'Ice thickness (m)');
heading(a,'Thickness dependence in cold ice','(b)');
text(a,.03,.05,sprintf('N = %d',nnz(cold)),'Units','normalized','FontSize',9);

% (c) Warm observations span multiple temperatures. The line illustrates
% the existing model at the median warm temperature, not a fit to all
% orange points as if they shared that temperature.
a=ax(3); hh=linspace(min(H(warm)),max(H(warm)),250)';
xline(a,hc,'--','Color',light,'LineWidth',1.1,'HandleVisibility','off');
plot(a,hh,predict_density(Tw+zeros(size(hh)),hh,p,cfg),'-','Color',orange, ...
    'LineWidth',2,'HandleVisibility','off');
points(a,H,Y,warm,orange);
xlim(a,xH); xlabel(a,'Ice thickness (m)'); ylabel(a,'Ice density (kg m^{-3})');
heading(a,'Thickness dependence in warm ice','(c)');
text(a,.03,.94,sprintf('N = %d; model at T = %.1f \\circC',nnz(warm),Tw), ...
    'Units','normalized','FontSize',9,'Color',black,'VerticalAlignment','top');
text(a,hc+.06,yL(2)-2,sprintf('h_c = %.1f m',hc),'VerticalAlignment','top', ...
    'FontSize',9,'Color',black);

% (d) Direct visual comparison of warming for thin and thick ice. Lines
% use actual group median thicknesses and the unchanged full fit. The
% straight segments illustrate the temperature-dependent branch weighting.
a=ax(4);
% Draw model curves only within the observed temperature range of each group.
ttThin=curve_grid(T(thin),Tc); ttThick=curve_grid(T(thick),Tc);
xline(a,Tc,'--','Color',light,'LineWidth',1.1,'HandleVisibility','off');
points(a,T,Y,thin,orange); points(a,T,Y,thick,blue);
l1=plot(a,ttThin,predict_density(ttThin,hThin+zeros(size(ttThin)),p,cfg),'-', ...
    'Color',orange,'LineWidth',2);
l2=plot(a,ttThick,predict_density(ttThick,hThick+zeros(size(ttThick)),p,cfg),'-', ...
    'Color',blue,'LineWidth',2);
xlim(a,xT); xlabel(a,'Ice temperature (\circC)');
heading(a,'Temperature–thickness interaction','(d)');
text(a,Tc-.18,yL(2)-2,sprintf('%.2f \\circC',Tc),'HorizontalAlignment','right', ...
    'VerticalAlignment','top','FontSize',9,'Color',black);
legend(a,[l1 l2],{sprintf('h < 1 m (N = %d; line: %.2f m)',nnz(thin),hThin), ...
    sprintf('h \\geq %.1f m (N = %d; line: %.2f m)',hc,nnz(thick),hThick)}, ...
    'Location','southwest','Box','off','FontSize',8.5);

% Scope and model key belong in the response figure caption: pack ice only
% (N=107); lines use the existing calibration based on all 126 cores.
% Include observed extrema in all panels, even for narrow group samples.
linkaxes(ax,'y');

outFig=fullfile(root,'figures'); outRes=fullfile(root,'results');
if ~isfolder(outFig),mkdir(outFig);end
if ~isfolder(outRes),mkdir(outRes);end
out=fullfile(outFig,'R17_piecewise_logic.png');
exportgraphics(fig,out,'Resolution',300);
writetable(stats,fullfile(outRes,'R17_piecewise_logic_statistics.csv'));
fprintf('\nR17: observational motivation for the existing piecewise model\n');
fprintf('N = %d; fitted Tcrit = %.2f C; fitted warm hcrit = %.2f m\n',numel(T),Tc,hc);
fprintf('Panel d: thin h < 1 m (N=%d), thick h >= %.2f m (N=%d); intermediate omitted (N=%d).\n', ...
    nnz(thin),hc,nnz(thick),nnz(~thin & ~thick));
disp(stats);
fprintf('Saved %s\n',out);
end

function points(a,x,y,q,c)
% Only actual pack-ice observations are displayed.
scatter(a,x(q),y(q),23,c,'o','filled', ...
    'MarkerFaceAlpha',.64,'MarkerEdgeColor','none','HandleVisibility','off');
end

function heading(a,s,label)
% Match manuscript style: separate letters outside upper-left axes corners.
title(a,s,'FontWeight','normal','FontSize',10,'Interpreter','none');
text(a,-.145,1.035,label,'Units','normalized','FontName','Arial', ...
    'FontSize',10,'FontWeight','normal','HorizontalAlignment','left', ...
    'VerticalAlignment','bottom','Clipping','off','Interpreter','none');
end

function t=curve_grid(T,Tc)
% Include the breakpoint exactly when it lies within the observed range.
t=linspace(min(T),max(T),250)';
if Tc>=min(T) && Tc<=max(T), t=sort(unique([t;Tc])); end
end

function y=predict_density(T,h,p,cfg)
% Identical equations to R01_cross_validation, checked against saved fit.
c=nan(size(h)); q=h<=cfg.h_cold_peak;
c(q)=p(5)+(cfg.rho_cold_peak-p(5)).*h(q)./cfg.h_cold_peak;
c(~q)=cfg.rho_cold_peak+(cfg.rho_cold_high-cfg.rho_cold_peak).* ...
    (min(h(~q),cfg.h_cold_high)-cfg.h_cold_peak)./(cfg.h_cold_high-cfg.h_cold_peak);
warm=p(2)+p(3).*(min(h,p(4))-p(4));
w=ones(size(T)); q=T>p(1); w(q)=T(q)./p(1); w=max(0,min(1,w));
y=w.*c+(1-w).*warm;
end
