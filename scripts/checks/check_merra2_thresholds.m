%% check_merra2_thresholds.m
% Diagnostic for the published, rounded MERRA-2 SM-LG density formulations.
% Compares the observed-snow 5-cm threshold and regional 9-cm threshold.
% Uses identical MERRA-2 snow data and common valid core subsets.
% Density branches are held fixed; NO parameters are refitted.
%
% Place in <repository>/scripts/checks/ and run:
%   check_merra2_thresholds
%
% Inputs: <repository>/data/final/snow_model_matchups_with_models.mat (table D).
% Outputs: console table and two-panel diagnostic figure (not saved).
% IMPORTANT: Diagnostic freeboard uses weighed density, so its errors are
% reconstruction errors, NOT independent satellite prediction errors.

clearvars; clc;
repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
inputFile = fullfile(repoRoot,'data','final','snow_model_matchups_with_models.mat');
assert(isfile(inputFile),'Missing input file: %s',inputFile);
S = load(inputFile,'D');
assert(isfield(S,'D') && istable(S.D),'Input must contain table D.');
D = S.D;
required = {'date','dataset','ice_thickness_m','hs_merra','density_lab_kgm3'};
missing = setdiff(required,D.Properties.VariableNames);
assert(isempty(missing),'Missing D fields: %s',strjoin(missing,', '));

% Match manuscript Arctic Ocean subset, excluding coastal Svalbard cores.
isArctic = ~contains(lower(string(D.dataset)),'svalbard');
h = double(D.ice_thickness_m(:));
hs = double(D.hs_merra(:));
rho = double(D.density_lab_kgm3(:));
date = D.date(:);
if ~isdatetime(date), date = datetime(date); end
valid = isArctic(:) & isfinite(h) & h>0 & isfinite(hs) & hs>=0 & ...
        isfinite(rho) & ~isnat(date);
h = h(valid); hs = hs(valid); rho = rho(valid); date = date(valid);
assert(~isempty(rho),'No valid Arctic Ocean cores with MERRA-2 snow.');

% Diagnostic freeboard: identical hydrostatic conversion to Figure S3.
aug1 = datetime(year(date),8,1);
idx = date < aug1;
aug1(idx) = datetime(year(date(idx))-1,8,1);
rhoSnow = 239.78 + 0.35.*days(date-aug1);
rhoSea = 1024;
hf = max(0, h - (rho.*h + rhoSnow.*hs)./rhoSea);

% Use the rounded density branches published in the latest manuscript.
% Thickness-based: snow-free 861+20*h until 2 m, then 901.
% Snow-covered: 907 -> 911 at 1.1 m; then slope -1.0 kg m^-3/m.
rhoLowH = 861 + 20.*min(h,2.0);
rhoHighH = 907 + (4/1.1).*min(h,1.1) - max(h-1.1,0);

% Freeboard-based: snow-free 865+125*hf until 0.28 m, then 900.
% Snow-covered: 911 to 0.20 m; decreases at 20 kg m^-3/m thereafter.
rhoLowF = 865 + 125.*min(hf,0.28);
rhoHighF = 911 - 20.*max(hf-0.20,0);

thresholdCm = [5;9];
modelName = strings(4,1);
threshold = zeros(4,1); N = zeros(4,1);
RMSE = zeros(4,1); Bias = zeros(4,1); R2 = zeros(4,1);
predH = zeros(numel(rho),2); predF = zeros(numel(rho),2);
for k=1:2
    w = min(max(hs/(thresholdCm(k)/100),0),1);
    predH(:,k) = (1-w).*rhoLowH + w.*rhoHighH;
    predF(:,k) = (1-w).*rhoLowF + w.*rhoHighF;
    for mode=1:2
        j = (mode-1)*2+k;
        if mode==1
            modelName(j) = "Thickness + MERRA-2 snow";
            yhat = predH(:,k);
        else
            modelName(j) = "Diagnostic freeboard + MERRA-2 snow";
            yhat = predF(:,k);
        end
        e = yhat-rho;
        threshold(j) = thresholdCm(k);
        N(j) = numel(rho);
        RMSE(j) = sqrt(mean(e.^2));
        Bias(j) = mean(e);
        R2(j) = 1-sum(e.^2)/sum((rho-mean(rho)).^2);
    end
end
results = table(modelName,threshold,N,RMSE,Bias,R2, ...
    'VariableNames',{'Model','Threshold_cm','N','RMSE_kgm3','Bias_kgm3','R2'});
fprintf('\nMERRA-2 SM-LG snow threshold comparison (same %d cores)\n',numel(rho));
fprintf('Fixed rounded manuscript branches; no refitting.\n');
disp(results);
fprintf('Delta RMSE (9 cm minus 5 cm), thickness: %+0.3f kg/m3\n',RMSE(2)-RMSE(1));
fprintf('Delta RMSE (9 cm minus 5 cm), diagnostic freeboard: %+0.3f kg/m3\n',RMSE(4)-RMSE(3));

% Changes can occur only for cores with MERRA-2 snow below 9 cm.
fprintf('Snow <5 cm: %d; 5-9 cm: %d; >=9 cm: %d\n', ...
    sum(hs<0.05),sum(hs>=0.05 & hs<0.09),sum(hs>=0.09));

figure('Name','MERRA-2 SM-LG: 5 vs 9 cm threshold','Color','w');
t = tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
title(t,'Fixed coefficients, same MERRA-2 snow and Arctic Ocean cores');
for mode=1:2
    ax=nexttile(t); hold(ax,'on');
    if mode==1
        p=predH; title(ax,'Thickness-based');
    else
        p=predF; title(ax,'Diagnostic-freeboard reconstruction');
    end
    scatter(ax,rho,p(:,1),22,'o','DisplayName','5 cm');
    scatter(ax,rho,p(:,2),22,'x','DisplayName','9 cm');
    lim=[min([rho;p(:)])-3 max([rho;p(:)])+3];
    plot(ax,lim,lim,'k--','DisplayName','1:1');
    xlim(ax,lim); ylim(ax,lim); axis(ax,'square'); grid(ax,'on');
    xlabel(ax,'Weighed density (kg m^{-3})');
    ylabel(ax,'Parameterized density (kg m^{-3})');
    legend(ax,'Location','best');
end
fprintf('\nNOTE: Diagnostic freeboard was computed from weighed density.\n');
fprintf('These are NOT CryoSat-2 satellite-predictor matchup statistics.\n');
