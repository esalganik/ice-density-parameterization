function R14_figure_snow_threshold
% R14 - Focused threshold figure, using the existing R14 results only.
% Run R14_snow_threshold_robustness first if its MAT file is absent.
% This is a separate plotting script; no resampling, fitting or threshold
% changes. The original diagnostic tables, curves and bootstrap draws remain.
% All output is under revision/figures. PNG only; existing figure name.
root=fileparts(mfilename('fullpath'));
fig=fullfile(root,'figures');if ~isfolder(fig),mkdir(fig);end
fn=fullfile(root,'data','R14_snow_threshold_robustness.mat');
assert(isfile(fn),'Run R14_snow_threshold_robustness first: %s',fn);
S=load(fn,'Curves','Opt','Snow','wnames');
Curves=S.Curves;Opt=S.Opt;Snow=S.Snow;wnames=S.wnames;
cl=[.30 .30 .30];ch=[.80 .47 .15];cs=[.18 .43 .68];cw=[.82 .35 .16];
ref=[.57 .57 .57];purple=[.55 .36 .67];
f=figure('Color','w','Units','centimeters','Position',[2 2 23 19]);
pos=[.13 .61 .34 .29;.64 .61 .34 .29;.13 .105 .34 .30;.64 .105 .34 .30];
ax=gobjects(4,1);
for k=1:4
 ax(k)=axes(f,'Units','normalized','Position',pos(k,:));hold(ax(k),'on');
 set(ax(k),'FontName','Arial','FontSize',10,'Box','off','TickDir','out', ...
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
 hh(k)=plot(ax(1),z.Threshold_cm,z.RMSE,'Color',colors(k,:),'LineWidth',1.8);
 plot(ax(1),o.Optimum_cm,o.MinRMSE,'o','Color',colors(k,:),'MarkerFaceColor','w', ...
  'MarkerSize',5.5,'LineWidth',1.3,'HandleVisibility','off');
end
assert(all(N==N(1)),'Comparison must use the identical matched sample.');
% Stagger the three labels in x and y so the two regional minima remain
% distinguishable. All label values come directly from the saved optima.
labelX=optX+[-1.0; 2.8; 1.0];
labelY=optY+[-.55; -.68; 1.05];
for k=1:3
 plot(ax(1),[optX(k) labelX(k)],[optY(k) labelY(k)],'-', ...
  'Color',colors(k,:),'LineWidth',.6,'HandleVisibility','off');
 text(ax(1),labelX(k),labelY(k),sprintf('%.1f cm',optX(k)), ...
  'FontSize',8.5,'Color',colors(k,:),'HorizontalAlignment','center', ...
  'VerticalAlignment','middle','BackgroundColor','w','Margin',.5,'Clipping','on');
end
yl=ylim(ax(1)); ylim(ax(1),[min(yl(1),min(labelY)-.3) yl(2)]);
xlabel(ax(1),'Snow threshold (cm)');ylabel(ax(1),'Density RMSE (kg m^{-3})');
heading(ax(1),'a',sprintf('Matched predictors (N = %d)',N(1)),1.22);
lg=legend(ax(1),hh,{'Local','Hybrid','Satellite'},'Orientation','horizontal','Box','off','FontSize',9);
lg.Units='normalized';lg.Position=[.13 .91 .34 .033];
% (b) Same fixed cold low-snow subset for every tested threshold.
labels=["All","Cold","Warmer","Cold predictor <9 cm"];
colors=[cl;cs;cw;purple]; hh=gobjects(4,1); names=cell(4,1);
short={'All','Cold','Warmer','Cold, snow <9 cm'};
for k=1:4
 z=Curves(Curves.Cohort=="Satellite matched"&Curves.Weighting=="Core"&Curves.Group==labels(k),:);
 assert(~isempty(z)&&all(z.N==z.N(1)));
 hh(k)=plot(ax(2),z.Threshold_cm,z.RMSE,'Color',colors(k,:),'LineWidth',1.8);
 names{k}=sprintf('%s (%d)',short{k},z.N(1));
end
xlabel(ax(2),'Snow threshold (cm)');ylabel(ax(2),'Density RMSE (kg m^{-3})');
heading(ax(2),'b','Satellite thermal regimes',1.22);
lg=legend(ax(2),hh,names,'NumColumns',2,'Orientation','horizontal','Box','off','FontSize',8.5);
lg.Units='normalized';lg.Position=[.60 .903 .38 .052];
for k=1:2
 xlim(ax(k),[1 25]);xticks(ax(k),[1 5 9 15 20 25]);
 xline(ax(k),5,':','5 cm','Color',ref,'LabelVerticalAlignment','top','HandleVisibility','off');
 xline(ax(k),9,'--','9 cm','Color',ref,'LabelVerticalAlignment','top','HandleVisibility','off');
end
% (c) Satellite-only threshold optimum and descriptive campaign bootstrap.
z=Opt(Opt.Cohort=="Satellite matched",:);[tf,j]=ismember(wnames,z.Weighting);
assert(all(tf)&&numel(j)==6);z=z(j,:);yy=(1:height(z))';mid=z.BootMedian_cm;
q1=errorbar(ax(3),mid,yy-.09,mid-z.BootP025_cm,z.BootP975_cm-mid,'horizontal','o', ...
 'Color',cs,'MarkerFaceColor',cs,'MarkerSize',4.5,'LineWidth',1.25,'CapSize',5,'LineStyle','none');
q2=plot(ax(3),z.Optimum_cm,yy+.09,'x','Color',[.12 .12 .12],'MarkerSize',6.5,'LineWidth',1.4);
set(ax(3),'YDir','reverse');ylim(ax(3),[.5 6.5]);yticks(ax(3),yy);yticklabels(ax(3),cellstr(wnames));
xlim(ax(3),[min(1,5*floor(min(z.BootP025_cm)/5)) max(20,5*ceil(max(z.BootP975_cm)/5))]);
xlabel(ax(3),'Optimal threshold (cm)');heading(ax(3),'c','Satellite weighting and uncertainty',1.20);
lg=legend(ax(3),[q1 q2],{'95% interval + median','Point optimum'},'Orientation','horizontal','Box','off','FontSize',8.5);
lg.Units='normalized';lg.Position=[.13 .417 .37 .035];
% (d) The duplicate full/matched core-grid comparison is omitted only if
% the actual snow-covered subset is identical in count and fitted statistics.
allSnow=Snow(Snow.Group=="All snow-covered",:);
zfull=allSnow(allSnow.Product=="Core-grid full",:);zmatch=allSnow(allSnow.Product=="Core-grid matched",:);
assert(height(zfull)==1&&height(zmatch)==1);
assert(zfull.N==zmatch.N&&abs(zfull.AlphaLS-zmatch.AlphaLS)<1e-10&&abs(zfull.AlphaRatio-zmatch.AlphaRatio)<1e-10, ...
 'Full and matched snow-covered samples no longer agree. Retain both comparisons.');
zs=allSnow(allSnow.Product=="CS2-grid matched",:);assert(height(zs)==1);
z=[zmatch;zs]; assert(all(z.N==z.N(1)));
hh=gobjects(2,1);
for k=1:2
 if k==1
  mid=z.LSBootMedian_cm;lo=z.LSBoot025_cm;hi=z.LSBoot975_cm;point=z.EquivalentLS_cm;col=cs;
 else
  mid=z.RatioBootMedian_cm;lo=z.RatioBoot025_cm;hi=z.RatioBoot975_cm;point=z.EquivalentRatio_cm;col=ch;
 end
 yy=(1:2)'+(k-1.5)*.24;
 hh(k)=errorbar(ax(4),mid,yy-.035,mid-lo,hi-mid,'horizontal','o','Color',col, ...
  'MarkerFaceColor',col,'MarkerSize',4.5,'LineWidth',1.25,'CapSize',5,'LineStyle','none');
 % Vertical displacement distinguishes marker types only, not a third variable.
 plot(ax(4),point,yy+.035,'x','Color',[.12 .12 .12],'MarkerSize',6.5,'LineWidth',1.3,'HandleVisibility','off');
end
set(ax(4),'YDir','reverse');ylim(ax(4),[.5 2.5]);yticks(ax(4),1:2);yticklabels(ax(4),{'Core-site SM-LG','CS2-grid SM-LG'});
low=min([z.LSBoot025_cm;z.RatioBoot025_cm;5]);high=max([z.LSBoot975_cm;z.RatioBoot975_cm;9]);
xlim(ax(4),[5*floor((low-.1)/5) 5*ceil(high/5)]);
xlabel(ax(4),'Snow-equivalent threshold (cm)');heading(ax(4),'d',sprintf('Snow-only scaling (N = %d)',z.N(1)),1.20);
lg=legend(ax(4),hh,{'Origin fit','Ratio of means'},'Orientation','horizontal','Box','off','FontSize',9);
lg.Units='normalized';lg.Position=[.64 .417 .34 .035];
for k=3:4
 xline(ax(k),5,':','Color',ref,'HandleVisibility','off');
 xline(ax(k),9,'--','Color',ref,'HandleVisibility','off');
end
for k=1:4,ax(k).Position=pos(k,:);end
drawnow;
exportgraphics(f,fullfile(fig,'R14_snow_threshold_robustness.png'),'Resolution',400);
fprintf('R14 figure updated from saved results. No changes to fits or bootstrap draws.\n');
end
function heading(ax,l,s,y)
text(ax,0,y,['(' l ') ' s],'Units','normalized','VerticalAlignment','bottom', ...
 'FontSize',11,'FontWeight','bold','Clipping','off','Interpreter','none');
end
