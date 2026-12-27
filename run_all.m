function run_all(mode,nBootstrap,scope)
% RUN_ALL  R1 production workflow (all outputs local; source data read-only).
% run_all                     % cached R1 table, 100 bootstrap samples, all stages
% run_all('cached',100,'core') % no satellite diagnostics or ridge/raw SI
% run_all('rebuild',1000)      % full raw processing, model matchups and all stages
% run_all('reuse',1000)        % validate and reuse existing R1 final table
if nargin<1 || isempty(mode), mode='cached'; end
if nargin<2 || isempty(nBootstrap), nBootstrap=100; end
if nargin<3 || isempty(scope), scope='all'; end
mode=validatestring(mode,{'cached','rebuild','reuse'});
scope=validatestring(scope,{'all','core'});
validateattributes(nBootstrap,{'numeric'},{'scalar','integer','positive'});
% Locate internal helpers without requiring any manual MATLAB path setup.
root=fileparts(mfilename('fullpath'));
addpath(fullfile(root,'scripts','utils'),'-begin');
paths=setup_repo(); root=paths.root;
preflight(mode,scope);
oldRng=rng; cleanup=onCleanup(@()rng(oldRng));
% Cached mode uses the bundled integrated R1 input table.
% Rebuild never falls back to cached data.
finalFile=fullfile(root,'data','final','snow_model_matchups_with_models.mat');
switch mode
    case 'cached'
        copyfile(fullfile(root,'data','cached','snow_model_matchups_with_models.mat'),finalFile,'f');
    case 'rebuild'
        CONTRASTS_processing(root);
        GoNorth_processing(root);
        MOSAIC_FYI_processing(root);
        MOSAiC_leg5_processing(root);
        MOSAiC_SYI_processing(root);
        Nansen_Legacy_processing(root);
        SUDARCO_processing(root);
        Svalbard_processing(root);
        CIRFA22_processing(root);
        merge_processed_summaries(root);
        add_SMLG_model_snow(root);
    case 'reuse'
        assert(isfile(finalFile),'No R1 final table. Use cached or rebuild.');
end
validate_integrated_data(root);
% Main manuscript and core-based SI.
logFile=fullfile(root,'results','manuscript_statistics.txt');
if isfile(logFile), delete(logFile); end
diary(logFile);
try
    manuscript_statistics(root);
catch ME
    diary off; rethrow(ME);
end
diary off;
run_production_fits(root,nBootstrap);
empirical_density_uncertainty(root);
make_figureS4_density_formulations(root);
make_figureS6_snow_model_evaluation(root);
% Production-held-out analyses required for supplementary figures.
% Intermediate files live in data/processed/ and results/, never revision/.
production_cross_validation;
make_figureS10_functional_forms;
make_figureS11_temperature_thickness_diagnostics;
production_snow_model_validation;


if strcmp(scope,'all')
    % Original SI source data and precomputed satellite climatologies.
    Ridges_processing(root);
    make_figureS1_mosaic_coring_density_figure(root);
    make_figureS2_ridge_density_figure(root);
    make_figure3(root);
    make_figureS5(root);
    % Production satellite analysis and SI figures, in dependency order.
    production_predictor_coverage;
    production_satellite_core_matchups;
    production_satellite_predictor_coverage;
    production_joint_scale_transfer;
    production_snow_threshold_robustness;
    make_figureS7_predictor_coverage;
    make_figureS8_satellite_density_comparison;
    make_figureS9_snow_threshold_sensitivity;
    make_figureS12_density_transition;
    % Check all main and supplementary figure outputs exist.
    required=[{'Fig1.png','Fig2.png','Fig3.png'}, ...
        arrayfun(@(k)sprintf('FigS%d.png',k),1:12,'UniformOutput',false)];
    for k=1:numel(required)
        assert(isfile(fullfile(root,'figures',required{k})), ...
            'Missing publication figure: %s',required{k});
    end
end
fprintf('\nR1 workflow complete: %s (%s, %s; %d bootstrap samples).\n',root,mode,scope,nBootstrap);
end
