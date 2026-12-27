function R16_CIRFA22_validation
% R16_CIRFA22_VALIDATION  Additional campaign-withheld validation for R1.
% Run after run_all('cached',100,'all') or equivalent full workflow.
% Reuses R01/R02 fitted and CIRFA22-withheld coefficients and R14 satellite
% threshold LOCO predictions. No refitting, raw-data reads or modifications
% to existing results. Fixed density anchors remain prescribed: conditional
% validation, not a fully independent calibration of all model constants.
% Diagnostic freeboard uses observed density: reconstruction only.
% Satellite freeboard is independently retrieved, but regional predictors
% are compared with local cores (not independent regional density truth).
root = fileparts(mfilename('fullpath'));
dat = fullfile(root,'data'); res = fullfile(root,'results'); fig = fullfile(root,'figures');
for d = {res,fig}, if ~isfolder(d{1}), mkdir(d{1}); end, end
A = load(fullfile(dat,'R01_cross_validation.mat'),'P','folds','cfg','pFull');
B = load(fullfile(dat,'R02_snow_model_validation.mat'),'P','folds','cfg');
C = load(fullfile(dat,'R07_colocated_predictor_offsets.mat'),'Q');
E = load(fullfile(dat,'R14_snow_threshold_robustness.mat'),'CoreCV','Folds','Opt');
P = A.P; Q = C.Q;
new = string(P.CampaignGroup)=="CIRFA22";
assert(nnz(new)==9 && height(P)==126,'Unexpected R1 temperature sample.');
F = A.folds(A.folds.Model=="LOCO" & A.folds.WithheldGroup=="CIRFA22",:);
assert(height(F)==1 && F.Status=="OK" && F.NTrain==117 && F.NPredicted==9,'Invalid R01 withheld fit.');
vars = {'Tcrit_C','WarmPlateau_kgm3','WarmSlope_kgm3_per_m','WarmHcrit_m','ColdRho0_kgm3'};
p0 = F{1,vars}; p1 = A.pFull;
a = {A.cfg.h_cold_peak,A.cfg.rho_cold_peak,A.cfg.h_cold_high,A.cfg.rho_cold_high};
y0 = predict_fast_fixed_hcrit_model(P.Temperature_C,P.Thickness_m,p0,a{:});
assert(max(abs(y0(new)-P.LOCO_kgm3(new)))<1e-8,'R01 withheld predictions differ.');
M = table(); K = table(); H = table();
M = [M; compare("Temperature + thickness",P.Observed_kgm3,y0,P.Fitted_kgm3,new)];
K = [K; coefficients("Temperature + thickness",string(vars),p0,p1)];
H = [H; cores("Temperature + thickness",P(new,:),y0(new),P.Fitted_kgm3(new))];
% R02: compare both calibrations on identical samples. Use the actual saved
% fold parameters and the unchanged R02 prediction equations (below).
for model = ["Thickness","DiagnosticFreeboard"]
    for product = ["Measured","ERA5","MERRA2"]
        Z = B.P(B.P.Model==model & B.P.SnowProduct==product & B.P.Eligible,:);
        j = Z.CampaignGroup=="CIRFA22";
        assert(height(Z)==107 && nnz(j)==9,'Unexpected R02 sample.');
        f0 = B.folds(B.folds.Model==model & B.folds.SnowProduct==product & B.folds.Evaluation=="LOCO" & B.folds.WithheldGroup=="CIRFA22",:);
        f1 = B.folds(B.folds.Model==model & B.folds.SnowProduct==product & B.folds.Evaluation=="Fit",:);
        assert(height(f0)==1 && height(f1)==1 && f0.Status=="OK" && f1.Status=="OK" && f0.NTrain==98 && f0.NPredicted==9,'Invalid R02 fold.');
        names = {'P1','P2','SnowLow_m','SnowHigh_m','P5','P6'};
        if model=="DiagnosticFreeboard", names=names(1:5); end
        p0 = f0{1,names}; p1 = f1{1,names};
        if model=="Thickness"
            y0=hi_rho_model(p0,Z.Thickness_m,Z.InputSnow_m,B.cfg.hiArgs{:});
        else
            y0=hf_rho_model(p0,Z.DiagnosticFreeboard_m,Z.InputSnow_m,B.cfg.hfArgs{:});
        end
        assert(max(abs(y0(j)-Z.LOCO_kgm3(j)))<1e-8,'R02 withheld predictions differ.');
        label=model+" / "+product;
        M=[M;compare(label,Z.Observed_kgm3,y0,Z.Fitted_kgm3,j)]; %#ok<AGROW>
        K=[K;coefficients(label,string(names),p0,p1)]; %#ok<AGROW>
        H=[H;cores(label,Z(j,:),y0(j),Z.Fitted_kgm3(j))]; %#ok<AGROW>
    end
end
% R14 uses rounded fixed density branches; only the snow threshold is
% optimized on satellite matches outside CIRFA22. Fixed 9 cm is reported
% separately as a prescribed benchmark, not a newly fitted threshold.
V=E.CoreCV(E.CoreCV.Cohort=="Satellite matched" & E.CoreCV.Weighting=="Core",:);
F=E.Folds(E.Folds.Cohort=="Satellite matched" & E.Folds.Weighting=="Core" & E.Folds.HeldOut=="CIRFA22",:);
O=E.Opt(E.Opt.Cohort=="Satellite matched" & E.Opt.Weighting=="Core",:);
j=V.Campaign=="CIRFA22";
assert(height(V)==85 && nnz(j)==9 && height(F)==1 && F.NTrain==76 && F.NTest==9 && height(O)==1,'Unexpected R14 satellite sample.');
[ok,ix]=ismember(V.InputRow,Q.InputRow); assert(all(ok) && numel(unique(V.InputRow))==height(V),'R07/R14 row mismatch.');
Z=Q(ix,:); assert(all(Z.Valid) && isequaln(Z.Observed_kgm3,V.Observed),'R07/R14 density mismatch.');
assert(all(string(Z.CampaignGroup)==V.Campaign),'R07/R14 campaign mismatch.');
assert(all(abs(V.Selected_cm(j)-F.Selected_cm)<1e-8),'R14 threshold mismatch.');
y0=satellite_density(Z.SatFB_m,Z.SatSnow_m,F.Selected_cm/100);
y1=satellite_density(Z.SatFB_m,Z.SatSnow_m,O.Optimum_cm/100);
assert(max(abs(y0(j)-V.LOCO(j)))<1e-8 && max(abs(V.Fixed9-Z.Satellite9))<1e-8,'R14 prediction mismatch.');
M=[M;compare("Satellite / tuned threshold",V.Observed,y0,y1,j)];
K=[K;coefficients("Satellite / tuned threshold","SnowHigh_cm",F.Selected_cm,O.Optimum_cm)];
H=[H;cores("Satellite / tuned threshold",Z(j,:),y0(j),y1(j))];
M=[M;stats("Satellite / fixed 9 cm","CIRFA22 / prescribed",V.Observed(j),V.Fixed9(j))];
H=[H;cores("Satellite / fixed 9 cm",Z(j,:),V.Fixed9(j),nan(nnz(j),1))];
% Report equal cell-interval weighting as a sensitivity to nine cores
% sharing only three independent satellite cell/time combinations.
[~,~,g]=unique(Z.CellTimeGroup(j)); cnt=accumarray(g,1); w=1./cnt(g); w=w/sum(w);
r=y0(j)-V.Observed(j); r9=V.Fixed9(j)-V.Observed(j);
Cell=table(numel(cnt),sqrt(sum(w.*r.^2)),sum(w.*r),sqrt(sum(w.*r9.^2)),sum(w.*r9), ...
 'VariableNames',{'NCellIntervals','TunedRMSE','TunedBias','Fixed9RMSE','Fixed9Bias'});
writetable(M,fullfile(res,'R16_CIRFA22_metrics.csv'));
writetable(K,fullfile(res,'R16_CIRFA22_coefficients.csv'));
writetable(H,fullfile(res,'R16_CIRFA22_core_predictions.csv'));
writetable(Cell,fullfile(res,'R16_CIRFA22_satellite_cell_weighting.csv'));
% One small figure: independent predictor evaluations, no diagnostic FB.
% Publication response uses no figure from this diagnostic.
% Set to true only for optional exploratory plotting.
makeExtraPlot = false;
if makeExtraPlot
f=figure('Color','w','Position',[100 100 920 430],'Visible','off');
tl=tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
plot_panel(nexttile(tl),H(H.Model=="Temperature + thickness",:),'(a) Temperature + thickness');
plot_panel(nexttile(tl),H(H.Model=="Satellite / tuned threshold",:),'(b) Satellite freeboard + snow');
exportgraphics(f,fullfile(fig,'R16_CIRFA22_validation.png'),'Resolution',300); close(f);
end
fprintf('\nR16: CIRFA22 held-out validation (fixed branch anchors retained)\n');
disp(M(M.Sample=="CIRFA22 / withheld" | M.Sample=="CIRFA22 / prescribed",:));
fprintf('Satellite threshold without CIRFA22: %.1f cm; extended fit: %.1f cm.\n',F.Selected_cm,O.Optimum_cm);
disp(Cell);
fprintf('Full comparison tables and figure saved under %s\n',root);
end

function M=compare(label,y,y0,y1,new)
% Fitted skill on the same legacy sample separates coefficient changes
% from a change in sample composition. Withheld scores are the test.
M=[stats(label,"Legacy / original fit",y(~new),y0(~new)); ...
   stats(label,"Legacy / extended fit",y(~new),y1(~new)); ...
   stats(label,"All / extended fit",y,y1); ...
   stats(label,"CIRFA22 / withheld",y(new),y0(new)); ...
   stats(label,"CIRFA22 / extended fit",y(new),y1(new))];
end
function T=stats(label,sample,y,p)
assert(all(isfinite(y)&isfinite(p)),'Nonfinite R16 predictions.');
e=p-y; sst=sum((y-mean(y)).^2); r2=NaN;
if sst>0, r2=1-sum(e.^2)/sst; end
T=table(string(label),string(sample),numel(y),mean(e),sqrt(mean(e.^2)),mean(abs(e)),r2, ...
 'VariableNames',{'Model','Sample','N','Bias_kgm3','RMSE_kgm3','MAE_kgm3','R2'});
end
function T=coefficients(label,n,p0,p1)
n=n(:); p0=p0(:); p1=p1(:);
T=table(repmat(string(label),numel(n),1),n,p0,p1,p1-p0, ...
 'VariableNames',{'Model','Parameter','Original','Extended','Change'});
end
function T=cores(label,Z,y0,y1)
T=table(repmat(string(label),height(Z),1),Z.InputRow,string(Z.Core),Z.Observed_kgm3,y0,y1, ...
 'VariableNames',{'Model','InputRow','Core','Observed_kgm3','Withheld_kgm3','Extended_kgm3'});
end
function y=satellite_density(x,s,H)
% Same rounded fixed branches as R14; only the upper threshold varies.
x=max(x,0); L=865+125*min(x,.28); U=911-20*max(x-.20,0);
w=min(s./H,1); y=L+(U-L).*w;
end
function plot_panel(ax,Z,ttl)
y=Z.Observed_kgm3; p=Z.Withheld_kgm3; e=p-y;
lims=[floor(min([y;p])/5)*5-2.5 ceil(max([y;p])/5)*5+2.5];
plot(ax,lims,lims,'--','Color',[.5 .5 .5]); hold(ax,'on');
scatter(ax,y,p,48,[.15 .40 .65],'filled','MarkerEdgeColor','k');
axis(ax,'square'); xlim(ax,lims); ylim(ax,lims); box(ax,'on');
xlabel(ax,'Measured density (kg m^{-3})'); ylabel(ax,'Predicted density (kg m^{-3})');
title(ax,ttl,'FontWeight','normal');
text(ax,.04,.96,sprintf('N = %d\nRMSE = %.2f kg m^{-3}\nBias = %+.2f kg m^{-3}',numel(y),sqrt(mean(e.^2)),mean(e)), ...
 'Units','normalized','VerticalAlignment','top','FontSize',11);
set(ax,'FontSize',11,'Layer','top');
end

% Prediction equations copied unchanged from R01 and R02 for applying
% saved coefficients to the common legacy sample. No optimizer duplicated.
function rhohat = predict_fast_fixed_hcrit_model(T,h,p,h_cold_peak,rho_cold_peak,h_cold_high,rho_cold_high)
% Evaluate the fitted density parameterization.

Tcrit = p(1);
rho_warm_plateau = p(2);
warm_slope = p(3);
hcrit_warm = p(4);
rho_cold_0 = p(5);

rhoCold = cold_branch_density(h,rho_cold_0,h_cold_peak,rho_cold_peak,h_cold_high,rho_cold_high);
he_warm = min(h,hcrit_warm);
rhoWarm = rho_warm_plateau + warm_slope.*(he_warm - hcrit_warm);

wT = ones(size(T));
idxWarm = T > Tcrit;
wT(idxWarm) = T(idxWarm)./Tcrit;
wT = max(0,min(1,wT));

rhohat = wT.*rhoCold + (1 - wT).*rhoWarm;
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


function rho_m = hi_rho_model( ...
    p,x,hs,hi_ref_thick,rho_thick_at_ref,hi_thick_high,rho_thick_high_manual)
% Evaluate the ice-thickness/snow-thickness density parameterization.

rho_low_0 = p(1);
rho_low_const = p(2);
hs_low = p(3);
hs_high = p(4);
hi0_low = p(5);
rho_thick_0 = p(6);

rho_low = rho_low_0 + ...
    (rho_low_const - rho_low_0) .* min(max(x ./ hi0_low,0),1);

rho_thick = nan(size(x));

idx1 = x <= hi_ref_thick;
rho_thick(idx1) = rho_thick_0 + ...
    (rho_thick_at_ref - rho_thick_0) .* x(idx1) ./ hi_ref_thick;

idx2 = x > hi_ref_thick;
rho_thick(idx2) = rho_thick_at_ref + ...
    (rho_thick_high_manual - rho_thick_at_ref) .* ...
    (x(idx2) - hi_ref_thick) ./ (hi_thick_high - hi_ref_thick);

denom = max(hs_high - hs_low,1e-6);
w = min(max((hs - hs_low) ./ denom,0),1);

rho_m = (1 - w).*rho_low + w.*rho_thick;

end



function rho_m = hf_rho_model(p,x,hs,hf_ref_thick,rho_thick_const,hf_thick_high,rho_thick_high_manual)
% Evaluate the freeboard/snow-thickness density parameterization.

rho_low_0 = p(1);
rho_low_const = p(2);
hs_low = p(3);
hs_high = p(4);
hf0_low = p(5);

rho_low = rho_low_0 + ...
    (rho_low_const - rho_low_0) .* min(max(x ./ hf0_low,0),1);

rho_thick = rho_thick_const .* ones(size(x));

idx = x > hf_ref_thick;
rho_thick(idx) = rho_thick_const + ...
    (rho_thick_high_manual - rho_thick_const) .* ...
    min(max((x(idx) - hf_ref_thick) ./ (hf_thick_high - hf_ref_thick),0),1);

denom = max(hs_high - hs_low,1e-6);
w = min(max((hs - hs_low) ./ denom,0),1);

rho_m = (1 - w).*rho_low + w.*rho_thick;

end


