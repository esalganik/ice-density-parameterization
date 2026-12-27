function make_figureS9_snow_threshold_sensitivity
% Publication Figure S9: sensitivity to snow-transition thickness.
% (a) Same 76 matched cores, different predictor representations.
% (b) Same satellite predictors, different fixed thermal subsets.
% Core-weighted RMSE curves from R14; not cross-validation curves.
% No fitting or resampling. Production supplementary figure; writes figures/FigS9.png.
repoRoot=fileparts(fileparts(fileparts(mfilename('fullpath'))));
root=repoRoot;
fig=fullfile(repoRoot,'figures');if ~isfolder(fig),mkdir(fig);end
fn=fullfile(root,'data','processed','R14_snow_threshold_robustness.mat');
assert(isfile(fn),'Run R14_snow_threshold_robustness first: %s',fn);
S=load(fn,'Curves','Opt');
Curves=S.Curves;Opt=S.Opt;
cl=[.30 .30 .30];ch=[.80 .47 .15];cs=[.18 .43 .68];cw=[.82 .35 .16];
ref=[.57 .57 .57];purple=[.55 .36 .67];
f=figure('Color','w','Units','centimeters','Position',[2 2 19 10.5]);
pos=[.105 .15 .36 .60;.605 .15 .36 .60];
ax=gobjects(2,1);
for k=1:2
 ax(k)=axes(f,'Units','normalized','Position',pos(k,:));hold(ax(k),'on');
 set(ax(k),'FontName','Arial','FontSize',10,'Box','on','TickDir','out', ...
 'XGrid','off','YGrid','off','LineWidth',.8,'Layer','top','TickLength',[.012 .012], ...
 'LabelFontSizeMultiplier',1,'TitleFontSizeMultiplier',1);
end
% (a) Common matched subset only. Full-dataset curves remain in R14 tables.
cohorts=["Local matched","Hybrid matched","Satellite matched"];
colors=[cl;ch;cs]; hh=gobjects(3,1); N=nan(3,1);
optX=nan(3,1); optY=nan(3,1);
for k=1:3
 z=Curves(Curves.Cohort==cohorts(k)&Curves.Weighting=="Core"&Curves.Group=="All",:);
 o=Opt(Opt.Cohort==cohorts(k)&Opt.Weighting=="Core",:);
 assert(~isempty(z)&&height(o)==1&&all(z.N==z.N(1)));
 N(k)=z.N(1);
 optX(k)=o.Optimum_cm; optY(k)=o.MinRMSE;
 hh(k)=plot(ax(1),z.Threshold_cm,z.RMSE,'Color',colors(k,:),'LineWidth',1.35);
 plot(ax(1),o.Optimum_cm,o.MinRMSE,'o','Color',colors(k,:),'MarkerFaceColor','w', ...
  'MarkerSize',5.5,'LineWidth',1.3,'HandleVisibility','off');
end
assert(all(N==N(1)),'Comparison must use the identical matched sample.');
xlabel(ax(1),'Snow threshold (cm)');ylabel(ax(1),'Density RMSE (kg m^{-3})');
heading(ax(1),'a','Predictor representation');
lg=legend(ax(1),hh,{'Local','Hybrid diagnostic','Satellite'},'Orientation','horizontal','Box','off','FontSize',9);
lg.Units='normalized';lg.Position=[.075 .80 .42 .055];
% (b) Same fixed cold low-snow subset for every tested threshold.
labels=["All","Cold","Warmer","Cold predictor <9 cm"];
colors=[cl;cs;cw;purple]; hh=gobjects(4,1); names=cell(4,1);
short={'All ice','Cold ice','Warmer ice','Cold, snow <9 cm'};
for k=1:4
 z=Curves(Curves.Cohort=="Satellite matched"&Curves.Weighting=="Core"&Curves.Group==labels(k),:);
 assert(~isempty(z)&&all(z.N==z.N(1)));
 hh(k)=plot(ax(2),z.Threshold_cm,z.RMSE,'Color',colors(k,:),'LineWidth',1.35);
 names{k}=sprintf('%s (%d)',short{k},z.N(1));
end
xlabel(ax(2),'Snow threshold (cm)');ylabel(ax(2),'Density RMSE (kg m^{-3})');
heading(ax(2),'b','Satellite predictors by thermal regime');
lg=legend(ax(2),hh,names,'NumColumns',2,'Orientation','horizontal','Box','off','FontSize',8.5);
lg.Units='normalized';lg.Position=[.585 .775 .40 .105];
for k=1:2
 xlim(ax(k),[1 25]);xticks(ax(k),[1 5 9 15 20 25]);
 xline(ax(k),5,':','Color',ref,'HandleVisibility','off');
 xline(ax(k),9,'--','Color',ref,'HandleVisibility','off');
end
ylim(ax(1),[8 18]); yticks(ax(1),8:2:18);
ylim(ax(2),[5 35]); yticks(ax(2),5:5:35);
for k=1:2, ax(k).Position=pos(k,:); end
drawnow;
exportgraphics(f,fullfile(fig,'FigS9.png'),'Resolution',400);
fprintf('Saved FigS9.png; original thresholds and RMSE curves unchanged.\n');
end
function heading(ax,l,s)
% Match S7/S8: panel letter outside the top-left corner, title centered.
% The titles sit above the legends to avoid overlapping the curves.
text(ax,-.08,1.31,['(' l ')'],'Units','normalized', ...
 'VerticalAlignment','top','FontSize',10,'FontWeight','normal', ...
 'Clipping','off','Interpreter','none');
text(ax,.5,1.31,s,'Units','normalized','HorizontalAlignment','center', ...
 'VerticalAlignment','top','FontSize',10,'FontWeight','normal', ...
 'Clipping','off','Interpreter','none');
end
