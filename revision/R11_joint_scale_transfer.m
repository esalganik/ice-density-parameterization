function R11_joint_scale_transfer
% R11 - Joint snow/freeboard scale transfer and snow threshold adjustment.
% Input: R07_colocated_predictor_offsets.mat (Q, including unmatched cores).
% No new datasets, spatial interpolation, or refitting of coefficients.
% The fixed rounded R07 density model is used throughout.
% A: local diagnostic FB + measured snow, 5 cm threshold.
% B: satellite FB + satellite snow, 5 cm threshold.
% C: satellite FB + satellite snow, 9 cm threshold.
% D: hybrid diagnostic FB + core-site SM-LG snow, 9 cm threshold.
% Differences are predictor-scale/retrieval differences, not proven biases.
% Preserving a local prediction is a diagnostic, NOT regional validation.
% Local diagnostic FB includes the observed density by construction.

root = fileparts(mfilename('fullpath'));
res = fullfile(root,'results'); dat = fullfile(root,'data');
fig = fullfile(root,'figures');
if ~isfolder(res), mkdir(res); end
if ~isfolder(fig), mkdir(fig); end
S = load(fullfile(dat,'R07_colocated_predictor_offsets.mat'),'Q');
Q = S.Q;
required = {'Valid','InputRow','CampaignGroup','Season','IceAge', ...
    'Temperature_C','CellTimeGroup','Observed_kgm3', ...
    'MeasuredSnow_m','RawDiagnosticFreeboard_m','CoreGridSnow_m', ...
    'HybridRawFB_m','SatSnow_m','SatFB_m','Local5','Satellite9','Hybrid9'};
assert(all(ismember(required,Q.Properties.VariableNames)), ...
    'R07 output schema differs. Use the Q table from R07.');
n0 = height(Q);
ok = Q.Valid & all(isfinite([Q.Temperature_C Q.CellTimeGroup ...
    Q.Observed_kgm3 Q.MeasuredSnow_m Q.RawDiagnosticFreeboard_m ...
    Q.CoreGridSnow_m Q.HybridRawFB_m Q.SatSnow_m Q.SatFB_m]),2) ...
    & Q.MeasuredSnow_m>=0 & Q.CoreGridSnow_m>=0 & Q.SatSnow_m>=0;
Q = Q(ok,:); n = height(Q);
assert(n>0 && numel(unique(Q.InputRow))==n,'No valid unique matched cores.');
f0 = Q.RawDiagnosticFreeboard_m; s0 = Q.MeasuredSnow_m;
f1 = Q.SatFB_m; s1 = Q.SatSnow_m;
y = Q.Observed_kgm3;
critLocal = .05; critGrid = .09;

%% Fixed predictions and exact decomposition
A = density(f0,s0,critLocal);
B = density(f1,s1,critLocal);
C = density(f1,s1,critGrid);
D = density(Q.HybridRawFB_m,Q.CoreGridSnow_m,critGrid);
assert(max(abs(A-Q.Local5))<1e-8 && ...
    max(abs(C-Q.Satellite9))<1e-8 && max(abs(D-Q.Hybrid9))<1e-8, ...
    'Predictions do not reproduce the rounded R07 model.');
P = Q;
P.A_Local5 = A; P.B_Satellite5 = B; P.C_Satellite9 = C; P.D_Hybrid9 = D;
P.Local9 = density(f0,s0,critGrid);
% 2 x 2 predictor substitution at both fixed thresholds.
% Average the two substitution orders to allocate interaction equally.
[P.SnowEffect5,P.FBEffect5,P.Interaction5] = effects(f0,s0,f1,s1,critLocal);
[P.SnowEffect9,P.FBEffect9,P.Interaction9] = effects(f0,s0,f1,s1,critGrid);
P.ScaleChange = B-A;
P.ThresholdChange = C-B;
P.RemainingChange = C-A;
P.SatelliteMinusHybrid = C-D;
P.LocalThresholdChange = P.Local9-A;
assert(max(abs(P.ScaleChange-P.SnowEffect5-P.FBEffect5))<1e-8);
assert(max(abs(C-P.Local9-P.SnowEffect9-P.FBEffect9))<1e-8);
assert(max(abs(P.RemainingChange-P.ScaleChange-P.ThresholdChange))<1e-8);
% Positive reduction = threshold brings prediction closer to local model.
% This is not necessarily closer to the true regional density.
P.AbsScaleReduction = abs(B-A)-abs(C-A);
P.AbsCoreErrorReduction = abs(B-y)-abs(C-y);
P.ErrA = A-y; P.ErrB = B-y; P.ErrC = C-y; P.ErrD = D-y;
P.SnowOffset_cm = 100*(s1-s0); P.FBOffset_cm = 100*(f1-f0);
P.BothPositive = s1>s0 & f1>f0;
P.Cold = Q.Temperature_C < -2.5;
% Saturation of the snow-covered branch, not physical snow presence.
P.LocalCovered5 = s0>=critLocal;
P.SatCovered5 = s1>=critLocal;
P.SatCovered9 = s1>=critGrid;
P.LocalWeight5 = min(s0/critLocal,1);
P.SatWeight5 = min(s1/critLocal,1);
P.SatWeight9 = min(s1/critGrid,1);
P.WeightChangeBefore = P.SatWeight5-P.LocalWeight5;
P.WeightChangeAfter = P.SatWeight9-P.LocalWeight5;
P.Transition = repmat("Local >=5, satellite >=9",n,1);
P.Transition(~P.LocalCovered5 & ~P.SatCovered9) = "Local <5, satellite <9";
P.Transition(~P.LocalCovered5 & P.SatCovered9) = "Local <5, satellite >=9";
P.Transition(P.LocalCovered5 & ~P.SatCovered9) = "Local >=5, satellite <9";
% If neither snow branch is saturated, preserving the local blend weight
% would require a satellite threshold s1/w0. This is diagnostic only;
% not a fitted or recommended threshold (undefined for w0=0 or s1=0).
P.WeightPreservingThreshold_cm = nan(n,1);
j = P.LocalWeight5>0 & P.LocalWeight5<1 & s1>0;
P.WeightPreservingThreshold_cm(j) = 100*s1(j)./P.LocalWeight5(j);

%% Paired group summaries, with core and cell-interval weighting
thermal = repmat("Warmer",n,1); thermal(P.Cold) = "Cold";
sets = {"All","All",true(n,1); ...
    "Thermal","Cold",P.Cold; "Thermal","Warmer",~P.Cold; ...
    "Offset","Both positive",P.BothPositive; ...
    "Offset","Other signs",~P.BothPositive; ...
    "Offset x thermal","Cold both positive",P.Cold & P.BothPositive; ...
    "Offset x thermal","Warmer both positive",~P.Cold & P.BothPositive; ...
    "Local regime","Local <5 cm",~P.LocalCovered5; ...
    "Local regime","Local >=5 cm",P.LocalCovered5; ...
    "Satellite regime","Satellite <5 cm",s1<.05; ...
    "Satellite regime","Satellite 5 to <9 cm",s1>=.05 & s1<.09; ...
    "Satellite regime","Satellite >=9 cm",s1>=.09; ...
    "Cold regime","Cold local <5 cm",P.Cold & ~P.LocalCovered5; ...
    "Cold regime","Cold satellite <9 cm",P.Cold & ~P.SatCovered9; ...
    "Cold regime","Cold local <5 and both positive",P.Cold & ~P.LocalCovered5 & P.BothPositive};
sets = addgroups(sets,"Season",string(P.Season));
sets = addgroups(sets,"Campaign",string(P.CampaignGroup));
sets = addgroups(sets,"Ice age",string(P.IceAge));
sets = addgroups(sets,"Transition",P.Transition);
sets = addgroups(sets,"Cold transition",P.Transition,P.Cold);
sets = addgroups(sets,"Warm transition",P.Transition,~P.Cold);
Summary = table(); Metrics = table();
for k=1:size(sets,1)
    q = sets{k,3}; if ~any(q), continue; end
    [~,~,ix] = unique(P.CellTimeGroup(q)); counts = accumarray(ix,1);
    wc = ones(nnz(q),1)/nnz(q); wb = 1./counts(ix); wb = wb/sum(wb);
    for mode=1:2
        w = wc; weighting = "Core";
        if mode==2, w=wb; weighting="Cell interval"; end
        avg = @(v) sum(w.*double(v(q)));
        rmsq = @(v) sqrt(sum(w.*v(q).^2));
        tol = 1e-8;
        r = table(string(sets{k,1}),string(sets{k,2}),weighting,nnz(q),numel(counts), ...
            avg(P.SnowOffset_cm),avg(P.FBOffset_cm),100*avg(P.BothPositive), ...
            avg(P.SnowEffect5),avg(P.FBEffect5),avg(P.ScaleChange), ...
            avg(P.ThresholdChange),avg(P.RemainingChange), ...
            avg(abs(P.ScaleChange)),avg(abs(P.RemainingChange)), ...
            avg(P.AbsScaleReduction),rmsq(P.ScaleChange),rmsq(P.RemainingChange), ...
            100*avg(P.AbsScaleReduction>tol),100*avg(P.AbsScaleReduction< -tol), ...
            100*avg(abs(P.AbsScaleReduction)<=tol), ...
            avg(P.AbsCoreErrorReduction),100*avg(P.AbsCoreErrorReduction>tol), ...
            avg(P.SatelliteMinusHybrid),avg(P.WeightChangeBefore),avg(P.WeightChangeAfter), ...
            100*avg(P.LocalCovered5),100*avg(P.SatCovered5),100*avg(P.SatCovered9), ...
            'VariableNames',{'Grouping','Group','Weighting','N','NCellIntervals', ...
            'SnowOffset_cm','FBOffset_cm','BothPositive_pct','SnowEffect5','FBEffect5', ...
            'ScaleChange','ThresholdChange','RemainingChange','MeanAbsScaleChange', ...
            'MeanAbsRemainingChange','MeanAbsReduction','RMSScaleChange','RMSRemainingChange', ...
            'CloserToLocal_pct','FurtherFromLocal_pct','UnchangedDistance_pct', ...
            'MeanAbsCoreErrorReduction','CloserToCore_pct','SatelliteMinusHybrid', ...
            'MeanWeightChange5','MeanWeightChange9','LocalCovered5_pct', ...
            'SatelliteCovered5_pct','SatelliteCovered9_pct'});
        Summary=[Summary;r]; %#ok<AGROW>
        vals=[A B C D]; names=["A Local5" "B Satellite5" "C Satellite9" "D Hybrid9"];
        for m=1:4
            p=vals(:,m); e=p-y;
            r=table(string(sets{k,1}),string(sets{k,2}),weighting,names(m), ...
                nnz(q),numel(counts),avg(e),rmsq(e),avg(abs(e)), ...
                100*avg(p<890),100*avg(p<890 & y>=890), ...
                'VariableNames',{'Grouping','Group','Weighting','Method','N', ...
                'NCellIntervals','Bias','RMSE','MAE','LowPrediction_pct','FalseLow_pctOfGroup'});
            Metrics=[Metrics;r]; %#ok<AGROW>
        end
    end
end

%% Console output and files
fprintf('R11: %d/%d cores, %d cell intervals, %d campaigns.\n', ...
    n,n0,numel(unique(P.CellTimeGroup)),numel(unique(P.CampaignGroup)));
fprintf('All changes below are in kg/m3 except predictor offsets (cm) and percentages.\n');
show = {'Grouping','Group','N','SnowOffset_cm','FBOffset_cm','SnowEffect5', ...
    'FBEffect5','ScaleChange','ThresholdChange','RemainingChange', ...
    'MeanAbsScaleChange','MeanAbsRemainingChange','CloserToLocal_pct','FurtherFromLocal_pct'};
q=Summary.Weighting=="Core" & ismember(Summary.Grouping, ...
    ["All" "Thermal" "Offset x thermal" "Season" "Cold regime" "Transition"]);
disp(Summary(q,show));
fprintf('Cell-balanced results (all and thermal):\n');
q=Summary.Weighting=="Cell interval" & ismember(Summary.Grouping,["All" "Thermal"]);
disp(Summary(q,show));
fprintf('Fixed model comparison against weighed local core densities:\n');
q=Metrics.Weighting=="Core" & ismember(Metrics.Grouping,["All" "Thermal" "Cold regime"]);
disp(Metrics(q,:));
writetable(P,fullfile(res,'R11_core_scale_transfer.csv'));
writetable(Summary,fullfile(res,'R11_scale_transfer_summary.csv'));
writetable(Metrics,fullfile(res,'R11_core_density_metrics.csv'));
save(fullfile(dat,'R11_joint_scale_transfer.mat'),'P','Summary','Metrics','critLocal','critGrid');

%% Four-panel empirical sensitivity figure
% Actual per-core changes at the local predictor coordinates. No averaging
% offsets across regimes and no interpolating sparse predictor support.
% Shared diverging scale enables direct comparison across all panels.
Z=[P.SnowEffect5 P.FBEffect5 P.ScaleChange P.RemainingChange];
cl=max(abs(Z(:))); cl=max(5,5*ceil(cl/5));
x=100*f0; h=100*s0;
xl=[min(-1,floor(min(x)/5)*5) max(30,ceil(max(x)/5)*5)];
yl=[0 max(10,ceil(max(h)/5)*5)];
% Publication response uses no figure from this diagnostic.
% Set to true only for optional exploratory plotting.
makeExtraPlot = false;
if makeExtraPlot
f=figure('Color','w','Units','centimeters','Position',[2 2 17 14]);
tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
titles={ '(a) Snow contribution, 5 cm','(b) Freeboard contribution, 5 cm', ...
    '(c) Joint scale change, 5 cm','(d) Remaining change, 9 cm'};
for k=1:4
    ax=nexttile(tl); hold(ax,'on');
    yline(ax,5,'--','Color',[.6 .6 .6],'HandleVisibility','off');
    xline(ax,0,':','Color',[.65 .65 .65],'HandleVisibility','off');
    % Circles: cold; triangles: warmer. Face color is actual density change.
    scatter(ax,x(P.Cold),h(P.Cold),30,Z(P.Cold,k),'o','filled', ...
        'MarkerEdgeColor',[.25 .25 .25],'LineWidth',.35);
    scatter(ax,x(~P.Cold),h(~P.Cold),40,Z(~P.Cold,k),'^','filled', ...
        'MarkerEdgeColor',[.25 .25 .25],'LineWidth',.35);
    xlim(ax,xl); ylim(ax,yl); caxis(ax,[-cl cl]);
    title(ax,titles{k},'FontWeight','normal');
    xlabel(ax,'Local ice freeboard (cm)'); ylabel(ax,'Local snow thickness (cm)');
    set(ax,'FontName','Arial','FontSize',10,'Box','on','TickDir','out', ...
        'XGrid','off','YGrid','off');
    if k==1
        p1=plot(ax,NaN,NaN,'o','MarkerSize',5,'Color',[.25 .25 .25], ...
            'MarkerFaceColor',[.7 .7 .7],'LineStyle','none');
        p2=plot(ax,NaN,NaN,'^','MarkerSize',6,'Color',[.25 .25 .25], ...
            'MarkerFaceColor',[.7 .7 .7],'LineStyle','none');
        legend(ax,[p1 p2],{'Cold','Warmer'},'Box','off','Location','northeast');
    end
end
cmap=interp1([0 .5 1],[.18 .39 .68; .96 .96 .96; .73 .22 .18],linspace(0,1,257));
colormap(f,cmap); cb=colorbar(ax); cb.Layout.Tile='east';
cb.Label.String='Density change (kg m^{-3})'; cb.FontSize=10;
exportgraphics(f,fullfile(fig,'R11_joint_scale_transfer.png'),'Resolution',300);
end
fprintf('R11 complete. No refit or regional bias correction.\n');
fprintf('Closeness to the local model is NOT independent validation of regional density.\n');
end

function p=density(f,h,crit)
% Exact rounded R07 formulation. Preserve missing data before clipping.
p=nan(size(f)); ok=isfinite(f)&isfinite(h)&h>=0;
x=max(f(ok),0); w=min(h(ok)/crit,1);
p(ok)=(1-w).*(865+125*min(x,.28))+w.*(911-20*max(x-.20,0));
end

function [snow,fb,interaction]=effects(f0,s0,f1,s1,crit)
p00=density(f0,s0,crit); p01=density(f0,s1,crit);
p10=density(f1,s0,crit); p11=density(f1,s1,crit);
snow=.5*((p01-p00)+(p11-p10));
fb=.5*((p10-p00)+(p11-p01));
interaction=p11-p10-p01+p00;
end

function sets=addgroups(sets,group,labels,base)
if nargin<4, base=true(size(labels)); end
u=unique(labels(base & ~ismissing(labels)));
for k=1:numel(u)
    sets(end+1,:)={group,u(k),base & labels==u(k)}; %#ok<AGROW>
end
end
