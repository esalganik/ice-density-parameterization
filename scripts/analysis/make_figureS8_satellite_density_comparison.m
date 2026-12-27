function make_figureS8_satellite_density_comparison
% Publication Figure S8: paired density comparison using saved R11 predictions.
% Both panels use the same matched cores and fixed 9 cm formulation.
% Agreement with local cores is not independent validation of regional density.
% Production supplementary figure; writes figures/FigS8.png only.
repoRoot=fileparts(fileparts(fileparts(mfilename('fullpath'))));
root=repoRoot;
fig=fullfile(repoRoot,'figures'); if ~isfolder(fig),mkdir(fig);end
fn=fullfile(root,'data','processed','R11_joint_scale_transfer.mat');
assert(isfile(fn),'Run R11_joint_scale_transfer first: %s',fn);
S=load(fn,'P'); P=S.P;
need=["InputRow","Valid","CellTimeGroup","Cold","Observed_kgm3", ...
 "D_Hybrid9","C_Satellite9"];
assert(all(ismember(need,string(P.Properties.VariableNames))),'Unexpected R11 table fields.');
assert(all(P.Valid)&&numel(unique(P.InputRow))==height(P),'Invalid or duplicate matched cores.');
x=P.Observed_kgm3; yh=P.D_Hybrid9; ys=P.C_Satellite9;
n=height(P); nc=numel(unique(P.CellTimeGroup)); coldMask=logical(P.Cold);
assert(all(isfinite([x;yh;ys]))&&any(coldMask)&&any(~coldMask));
blue=[.12 .40 .69]; orange=[.82 .36 .15]; gray=[.55 .55 .55]; ink=[.22 .22 .22];
f=figure('Color','w','Units','centimeters','Position',[2 2 19 10.5]);
pos=[.105 .17 .36 .65;.595 .17 .36 .65];
a=gobjects(2,1);
for k=1:2
 a(k)=axes(f,'Units','normalized','Position',pos(k,:)); hold(a(k),'on');
 set(a(k),'FontName','Arial','FontSize',10,'LineWidth',.8,'Box','on', ...
 'TickDir','out','Layer','top','XGrid','off','YGrid','off','TickLength',[.012 .012], ...
 'LabelFontSizeMultiplier',1,'TitleFontSizeMultiplier',1);
end
% (a,b) Identical observed core densities, identical thresholds and scales.
lo=10*floor(min([x;yh;ys])/10); hi=10*ceil(max([x;yh;ys])/10);
if lo==hi, hi=lo+10; end
Y={yh,ys}; heads={'Diagnostic predictors','Satellite predictors'};
for k=1:2
 plot(a(k),[lo hi],[lo hi],'-','Color',gray,'LineWidth',.85,'HandleVisibility','off');
 [hc,hw]=points(a(k),x,Y{k},coldMask,blue,orange);
 xlim(a(k),[lo hi]);ylim(a(k),[lo hi]);xticks(a(k),lo:10:hi);yticks(a(k),lo:10:hi);
 axis(a(k),'square');
 xlabel(a(k),'Weighed core density (kg m^{-3})');
 ylabel(a(k),'Predicted density (kg m^{-3})');
 e=Y{k}-x;
 text(a(k),.035,.97,sprintf('Bias = %+.1f kg m^{-3}\nRMSE = %.1f kg m^{-3}',mean(e),sqrt(mean(e.^2))), ...
 'Units','normalized','VerticalAlignment','top','FontSize',9,'Clipping','on');
 heading(a(k),char(96+k),heads{k});
 if k==1
  lg=legend(a(k),[hc hw],{sprintf('Cold ice: T_i < -2.5 °C (N = %d)',nnz(coldMask)), ...
   sprintf('Warmer ice: T_i \\geq -2.5 °C (N = %d)',nnz(~coldMask))}, ...
   'Orientation','horizontal','Box','off','FontSize',9,'Interpreter','tex');
  lg.Units='normalized';lg.Position=[.105 .935 .85 .045];
 end
end
for k=1:2, a(k).Position=pos(k,:); end
drawnow;
exportgraphics(f,fullfile(fig,'FigS8.png'),'Resolution',400);
fprintf('Saved FigS8.png: %d cores, %d cell intervals; existing predictions unchanged.\n',n,nc);
end
function [h1,h2]=points(a,x,y,c,b,w)
h1=scatter(a,x(c),y(c),32,b,'o','filled','MarkerEdgeColor','w','LineWidth',.45);
h2=scatter(a,x(~c),y(~c),39,w,'^','filled','MarkerEdgeColor','w','LineWidth',.45);
end
function heading(a,l,s)
title(a,s,'FontSize',10,'FontWeight','normal','Interpreter','none');
text(a,-.08,1.10,['(' l ')'],'Units','normalized', ...
 'VerticalAlignment','top','HorizontalAlignment','left','FontSize',10, ...
 'FontWeight','normal','Interpreter','none','Clipping','off');
end
