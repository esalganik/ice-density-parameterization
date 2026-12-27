function make_figureS7_predictor_coverage
% Publication Figure S7: satellite predictor coverage and extrapolation.
% Production supplementary figure. Read existing R04 and R04d MAT files only.
% Raw predictor space: uncapped snow, native retrieved freeboard.
% One hull from matched satellite predictors; no change to coverage masks.
% Maps show fractions of valid ice area-time at each native grid cell.
% Outputs: figures/FigS7.png. Requires original ncpolarm and Mapping Toolbox.
repoRoot=fileparts(fileparts(fileparts(mfilename('fullpath'))));
root=repoRoot;
dat=fullfile(root,'data','processed'); fig=fullfile(repoRoot,'figures');
if ~isfolder(fig), mkdir(fig); end
f04=fullfile(dat,'R04_predictor_coverage.mat');
f04d=fullfile(dat,'R04d_satellite_predictor_coverage.mat');
assert(isfile(f04),'Run R04_predictor_coverage first.');
assert(isfile(f04d),'Run R04d_satellite_predictor_coverage first.');
S=load(f04,'HF','HS','valid','W','D','snowCrit','threshold','xx','yy');
R=load(f04d,'Summary','DomainNames','ModeNames','Ref','Hull','MapOutside','MapLowOutside','M');
assert(isequal(size(S.HF),size(S.HS),size(S.valid),size(S.W)),'R04 array size mismatch.');
assert(all(S.W(~S.valid)==0)&&all(isfinite(S.W(:)))&&all(S.W(:)>=0),'Invalid weights.');
assert(abs(S.snowCrit-.09)<1e-12 && S.threshold==890,'Unexpected density or snow threshold.');
k=find(R.ModeNames=="Raw"); d=find(R.DomainNames=="Satellite matched");
assert(isscalar(k)&&isscalar(d),'Missing raw satellite domain.');
Ref=R.Ref; Hull=R.Hull; Summary=R.Summary; MapOutside=R.MapOutside; MapLowOutside=R.MapLowOutside;
M=R.M; assert(all(M.Valid)&&numel(unique(M.InputRow))==height(M),'Invalid matched cores.');
sat=[M.SatFB_m M.SatSnow_m]; assert(all(isfinite(sat),'all')&&all(sat(:,2)>=0));
assert(all(isfinite(M.Temperature_C)));
U=Ref{d,k}; K=Hull{d,k}; assert(isequal(unique(sat,'rows'),U),'Saved hull does not match satellite sample.');
HF=S.HF; HS=S.HS; W=S.W; months=[2 7]; names=["February" "July"];
assert(all(ismember(month(S.D),months))&&all(ismember(months,month(S.D))));
Xq=[HF(S.valid) HS(S.valid)];
assert(all(isfinite(Xq),'all')&&all(Xq(:,2)>=0));
% Preserve original R04d histogram bin edges (including hidden reference hulls).
allref=vertcat(Ref{:,k});
xlo=min([0;Xq(:,1);allref(:,1)]); xhi=max([.01;Xq(:,1);allref(:,1)]);
yhi=max([.01;Xq(:,2);allref(:,2)]);
xe=linspace(xlo,xhi,71); ye=linspace(0,yhi,71);
H=cell(1,2); maxH=-Inf;
for m=1:2
 im=month(S.D)==months(m); h=HF(:,:,im); s=HS(:,:,im); ww=W(:,:,im); q=ww>0;
 ix=discretize(h(q),xe); iy=discretize(s(q),ye); v=ww(q);
 assert(all(isfinite(ix)&isfinite(iy)),'Histogram excludes valid retrievals.');
 z=accumarray([iy ix],v,[numel(ye)-1 numel(xe)-1],@sum,0);
 z=100*z/sum(v); z(z<=0)=NaN; H{m}=log10(z);
 maxH=max(maxH,max(H{m}(:),[],'omitnan'));
end
cl=[-4 max(0,maxH)];
blue=[.12 .40 .69]; orange=[.82 .36 .15]; green=[.00 .47 .32];
f=figure('Color','w','Units','centimeters','Position',[2 2 19 23]);
% Compact layout: reserve 7.5% of figure height between rows for labels.
positions=[.09 .765 .36 .175; .49 .765 .36 .175; ...
           .09 .405 .36 .285; .49 .405 .36 .285; ...
           .09 .045 .36 .285; .49 .045 .36 .285];
barPositions=[.88 .765 .016 .175; .88 .045 .016 .645];
cold=M.Temperature_C< -2.5; predAxes=gobjects(2,1);
for m=1:2
 ax=axes(f,'Position',positions(m,:)); predAxes(m)=ax; hold(ax,'on');
 z=H{m}; imagesc(ax,(xe(1:end-1)+xe(2:end))/2,(ye(1:end-1)+ye(2:end))/2,z,'AlphaData',isfinite(z));
 set(ax,'YDir','normal','Color','w'); colormap(ax,flipud(gray(256))); clim(ax,cl);
 hh=plot(ax,U(K,1),U(K,2),'-','Color',green,'LineWidth',1.6);
 hc=scatter(ax,sat(cold,1),sat(cold,2),18,blue,'o','filled','MarkerEdgeColor','w','LineWidth',.4);
 hw=scatter(ax,sat(~cold,1),sat(~cold,2),22,orange,'^','filled','MarkerEdgeColor','w','LineWidth',.4);
 yline(ax,S.snowCrit,'--','9 cm','Color',[.4 .4 .4],'LineWidth',.8,'HandleVisibility','off');
 xlim(ax,[min(-.025,min(allref(:,1))-.01),max(.50,max(allref(:,1))+.01)]);
 ylim(ax,[0 max(.60,max(allref(:,2))+.01)]);
 xlabel(ax,'Ice freeboard (m)');
 if m==1, ylabel(ax,'Snow thickness (m)'); else, ax.YTickLabel={}; end
 title(ax,char(names(m)),'FontWeight','normal','FontSize',10);
 text(ax,-.08,1.16,sprintf('(%c)','a'+m-1),'Units','normalized','VerticalAlignment','top','FontSize',10);
 set(ax,'FontName','Arial','FontSize',10,'Box','on','Layer','top','LineWidth',.7,'TickDir','out');
 if m==1
lg=legend(ax,[hh hc hw],{'Satellite predictor envelope', ...
    sprintf('Cold ice (%d)',nnz(cold)),sprintf('Warmer ice (%d)',nnz(~cold))}, ...
    'Orientation','horizontal','NumColumns',3,'Box','off','FontSize',9);
  lg.Units='normalized'; lg.Position=[.15 .965 .76 .030];
 end
end
drawnow;
cb=colorbar(predAxes(2)); cb.Units='normalized'; cb.Position=barPositions(1,:);
ticks=-4:1:floor(cl(2)); cb.Ticks=ticks; cb.TickLabels=compose('%g',10.^ticks);
cb.FontSize=9; ylabel(cb,'Ice area-time per bin (%)');
for m=1:2, predAxes(m).Position=positions(m,:); end
assert(exist('ncpolarm','file')~=0,'Add the original R04 ncpolarm dependency to the MATLAB path.');
mapCmap=interp1([0 .25 .55 1],[.94 .97 1; .72 .84 .94; .32 .58 .79; .04 .20 .43],linspace(0,1,128));
[edgeLat,edgeLon]=native_corners(S.xx,S.yy);
mapAxes=gobjects(4,1);
for m=1:2
 row=Summary(Summary.Month==names(m)&Summary.Domain=="Satellite matched"&Summary.Space=="Raw",:);
 assert(height(row)==1);
 mp=MapOutside{d,k}; ml=MapLowOutside{d,k};
 ax=axes(f,'Position',positions(2+m,:)); mapAxes(m)=ax;
map_panel(ax,mp(:,:,m),sprintf('Outside envelope: %.1f%%',row.Outside_pct),char('c'+m-1));
 ax=axes(f,'Position',positions(4+m,:)); mapAxes(2+m)=ax;
map_panel(ax,ml(:,:,m),{sprintf('\\rho_i < %d kg m^{-3} and outside: %.1f%%',S.threshold,row.LowAndOutside_pct), ...
    sprintf('(%.1f%% of low-density predictions)',row.OutsideAmongLow_pct)},char('e'+m-1));
end
drawnow;
cb=colorbar(mapAxes(4)); cb.Units='normalized'; cb.Position=barPositions(2,:);
cb.Ticks=0:20:100; cb.FontSize=9; ylabel(cb,'Occurrence (% of valid ice area–time)');
for j=1:4, mapAxes(j).Position=positions(j+2,:); end
drawnow;
exportgraphics(f,fullfile(fig,'FigS7.png'),'Resolution',400);
fprintf('Saved FigS7.png; original coverage results unchanged.\n');
    function map_panel(ax,z,ttl,letter)
        pos=ax.Position; axes(ax);
        evalc("ncpolarm('lat',50,'lon',0);"); hold(ax,'on');
        land=findobj(ax,'Type','patch');
        for ii=1:numel(land)
            fc=land(ii).FaceColor;
            if isnumeric(fc) && numel(fc)==3 && all(fc>.55) && any(fc<.98)
                land(ii).FaceColor=[.87 .87 .87];
            end
        end
        zz=nan(size(edgeLat)); zz(1:end-1,1:end-1)=z;
        hp=pcolorm(edgeLat,edgeLon,zz); set(hp,'FaceColor','flat','EdgeColor','none');
        colormap(ax,mapCmap); clim(ax,[0 100]); set(ax,'Position',pos);
        title(ax,ttl,'FontWeight','normal','FontSize',10,'Interpreter','tex');
        text(ax,-0.08,1.10,['(' letter ')'],'Units','normalized','VerticalAlignment','top', ...
            'FontWeight','normal','FontSize',10,'Color','k');
    end
end

function [la,ln]=native_corners(x,y)
% Reconstruct the native regular 80 km projected grid at cell corners.
% The grid is affine in native stereographic coordinates; no data resampling.
[nr,nc]=size(x); [ii,jj]=ndgrid(1:nr,1:nc);
q=isfinite(x)&isfinite(y); M=[ones(nnz(q),1),ii(q),jj(q)];
bx=M\x(q); by=M\y(q);
assert(max(abs(M*bx-x(q)))<.1 && max(abs(M*by-y(q)))<.1, ...
    'Native coordinates are not a regular affine grid within 100 m.');
assert(abs(hypot(bx(2),by(2))-80)<.1 && abs(hypot(bx(3),by(3))-80)<.1, ...
    'Expected native 80 km cell spacing.');
[I,J]=ndgrid(.5:1:nr+.5,.5:1:nc+.5);
X=bx(1)+bx(2)*I+bx(3)*J; Y=by(1)+by(2)*I+by(3)*J;
% Inverse of polar_geometry: WGS84, true scale 70 N, lon0=-90.
a=6378.137; e=sqrt(6.6943799901413165e-3); pc=deg2rad(70);
tc=tan(pi/4-pc/2)/((1-e*sin(pc))/(1+e*sin(pc)))^(e/2);
mc=cos(pc)/sqrt(1-e^2*sin(pc)^2);
t=hypot(X,Y)*tc/(a*mc); phi=pi/2-2*atan(t);
for k=1:10
    phi=pi/2-2*atan(t.*((1-e*sin(phi))./(1+e*sin(phi))).^(e/2));
end
la=rad2deg(phi); ln=mod(atan2d(X,-Y)-90+180,360)-180;
end
