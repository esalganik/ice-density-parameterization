
function R33_satellite_density_baselines
% R33 - Benchmark satellite-based sea-ice density against simple baselines.
%
% Inputs:
%   revision/results/R07_core_matchups.csv
%
% Outputs:
%   revision/results/R33_baseline_comparison.csv
%   revision/results/R33_seasonal_baselines.csv
%   revision/results/R33_campaign_baselines.csv
%   revision/figures/R33_satellite_baselines.png
%
% Diagnostic comparison, NOT independent validation:
% S2026 was calibrated using overlapping ice-core observations.
% No coefficients or parameters are refitted in this script.

root = fileparts(mfilename('fullpath'));
res = fullfile(root,'results');
fig = fullfile(root,'figures');

if ~isfolder(res), mkdir(res); end
if ~isfolder(fig), mkdir(fig); end

inputFile = fullfile(res,'R07_core_matchups.csv');
assert(isfile(inputFile), 'Missing: %s', inputFile);

Q = readtable(inputFile,'TextType','string');

required = {'Valid','Observed_kgm3','Satellite9', ...
    'IceAge','Season','CampaignGroup','CellTimeGroup'};
assert(all(ismember(required,Q.Properties.VariableNames)), ...
    'Missing required columns in R07 CSV.');

% ------------------------------------------------------------
% 1. Select the same valid satellite matchups as R07
% ------------------------------------------------------------
if islogical(Q.Valid)
    valid = Q.Valid;
elseif isnumeric(Q.Valid)
    valid = Q.Valid == 1;
else
    valid = strcmpi(string(Q.Valid),'true') | ...
            string(Q.Valid) == "1";
end

valid = valid & ...
    isfinite(Q.Observed_kgm3) & ...
    isfinite(Q.Satellite9);

D = Q(valid,:);

fprintf('\nR33: %d valid satellite-matched cores\n',height(D));
fprintf('Distinct cell-time groups: %d\n', ...
    numel(unique(D.CellTimeGroup)));

assert(~isempty(D), 'No valid matchups found.');

% ------------------------------------------------------------
% 2. Construct conventional density baselines
% ------------------------------------------------------------
age = upper(strtrim(string(D.IceAge)));
isFYI = age == "FYI";
isOlder = ismember(age,["SYI","MYI","SYI/MYI"]);

assert(all(isFYI | isOlder), ...
    'Unknown ice-age labels: %s', ...
    strjoin(unique(age(~(isFYI | isOlder))),', '));

obs = double(D.Observed_kgm3);
n = height(D);

% S2026: original rounded satellite formulation
S2026 = double(D.Satellite9);

% Alexandrov et al. (2010), using observed ice-age labels
A2010 = nan(n,1);
A2010(isFYI)   = 916.7;
A2010(isOlder) = 882.0;

% Jutila et al. (2022), Eq. 7
% Negative-exponential freeboard-dependent density.
J2022 = 72.0 .* exp(-3.7 .* double(D.SatFB_m)) + 881.8;

% Conventional FYI density applied uniformly
Fixed917 = 916.7*ones(n,1);

% Descriptive reference: mean of the evaluated observations.
% This is an in-sample benchmark, not an independent predictor.
MeanDensity = mean(obs)*ones(n,1);

names = ["S2026";"A2010";"J2022"; ...
         "Fixed917";"SampleMean"];

pred = [S2026,A2010,J2022,Fixed917,MeanDensity];

% ------------------------------------------------------------
% 3. Pooled comparison, including separate ice-age classes
% ------------------------------------------------------------
groups = ["All";"FYI";"SYI_M YI"];
mask = {true(n,1),isFYI,isOlder};

Rows = table();

for g = 1:numel(groups)
    idx = mask{g};

    for j = 1:numel(names)
        p = pred(idx,j);
        y = obs(idx);
        e = p-y;

        row = table( ...
            groups(g),names(j),numel(y), ...
            mean(e),sqrt(mean(e.^2)),mean(abs(e)), ...
            'VariableNames',{'Group','Model','N', ...
            'Bias_kgm3','RMSE_kgm3','MAE_kgm3'});

        Rows = [Rows;row]; %#ok<AGROW>
    end
end

Rows.Group(Rows.Group=="SYI_M YI") = "SYI_MYI";

writetable(Rows,fullfile(res,'R33_baseline_comparison.csv'));

fprintf('\n=== Overall comparison ===\n');
disp(Rows(Rows.Group=="All",:));

% ------------------------------------------------------------
% 4. Seasonal comparison
% ------------------------------------------------------------
season = upper(strtrim(string(D.Season)));
seasons = ["DJF","MAM","JJA","SON"];

SeasonRows = table();

for s = 1:numel(seasons)
    idx = season == seasons(s);
    if ~any(idx), continue; end

    for j = 1:numel(names)
        e = pred(idx,j)-obs(idx);

        row = table( ...
            seasons(s),names(j),sum(idx), ...
            mean(e),sqrt(mean(e.^2)),mean(abs(e)), ...
            'VariableNames',{'Season','Model','N', ...
            'Bias_kgm3','RMSE_kgm3','MAE_kgm3'});

        SeasonRows = [SeasonRows;row]; %#ok<AGROW>
    end
end

writetable(SeasonRows, ...
    fullfile(res,'R33_seasonal_baselines.csv'));

% ------------------------------------------------------------
% 5. Campaign-specific comparison
% ------------------------------------------------------------
campaign = string(D.CampaignGroup);
campaigns = unique(campaign,'stable');

CampaignRows = table();

for c = 1:numel(campaigns)
    idx = campaign == campaigns(c);

    for j = 1:numel(names)
        e = pred(idx,j)-obs(idx);

        row = table( ...
            campaigns(c),names(j),sum(idx), ...
            mean(e),sqrt(mean(e.^2)),mean(abs(e)), ...
            'VariableNames',{'Campaign','Model','N', ...
            'Bias_kgm3','RMSE_kgm3','MAE_kgm3'});

        CampaignRows = [CampaignRows;row]; %#ok<AGROW>
    end
end

writetable(CampaignRows, ...
    fullfile(res,'R33_campaign_baselines.csv'));

% ------------------------------------------------------------
% 6. Paired improvement relative to fixed-density baselines
% ------------------------------------------------------------
rmse = sqrt(mean((pred-obs).^2,1));
rmseS = rmse(1);

fprintf('\n=== RMSE reduction relative to baselines ===\n');

for j = 2:numel(names)
    improvement = 100*(rmse(j)-rmseS)/rmse(j);
    fprintf('%-12s: RMSE %.2f -> %.2f kg/m3 (%+.1f%%)\n', ...
        names(j),rmse(j),rmseS,improvement);
end

% ------------------------------------------------------------
% 7. Summary figure
% ------------------------------------------------------------
% Publication response uses no figure from this diagnostic.
% Set to true only for optional exploratory plotting.
makeExtraPlot = false;
if makeExtraPlot
f = figure('Color','w','Position',[100 100 1150 450]);

tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

% Panel a: pooled RMSE
nexttile;
bar(rmse,'FaceColor',[0.45 0.55 0.65]);
ylabel('Density RMSE (kg m^{-3})');
set(gca,'XTick',1:numel(names), ...
    'XTickLabel',names,'XTickLabelRotation',30);
title('(a) All matched cores');
box on;

% Panel b: seasonal RMSE
nexttile;
seasonRMSE = nan(numel(seasons),numel(names));

for s = 1:numel(seasons)
    idx = season == seasons(s);
    if any(idx)
        seasonRMSE(s,:) = ...
            sqrt(mean((pred(idx,:)-obs(idx)).^2,1));
    end
end

bar(seasonRMSE,'grouped');
set(gca,'XTick',1:numel(seasons),'XTickLabel',seasons);
ylabel('Density RMSE (kg m^{-3})');
title('(b) Seasonal performance');
legend(names,'Location','northoutside', ...
    'Orientation','horizontal','FontSize',8);
box on;

exportgraphics(f, ...
    fullfile(fig,'R33_satellite_baselines.png'), ...
    'Resolution',300);
end

fprintf('\nSaved R33 tables and figure.\n');

end
