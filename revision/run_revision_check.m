function report = run_revision_check()
%RUN_REVISION_CHECK Clean-rebuild verification of GRL reviewer-response analyses.
% Place this file in <repository>/revision/ and call run_revision_check.
%
% IMPORTANT: Back up and empty revision/data and revision/results BEFORE use.
% This routine does not delete data/results. It moves existing revision/figures
% PNGs into a timestamped backup so the figure check cannot pass on stale PNGs.
% It leaves the main manuscript run_all.m and scripts/ untouched.
%
% All remaining scientific analyses are attempted in dependency order.
% Failure of an upstream analysis causes its dependent analyses to be SKIPPED.
% Verification-only backups and logs are written outside the repository.
% R14_figure_snow_threshold is included to reproduce reviewer Figure R8.

rev = fileparts(mfilename('fullpath'));
repo = fileparts(rev);
assert(isfile(fullfile(repo,'repo_paths.m')), ...
    'Place run_revision_check.m in the repository revision folder.');
assert(isfile(fullfile(repo,'data','final','snow_model_matchups_with_models.mat')), ...
    'Missing data/final/snow_model_matchups_with_models.mat in repository.');
assert(isfolder(fullfile(rev,'data')) && isfolder(fullfile(rev,'results')), ...
    'Create empty revision/data and revision/results after archiving them.');
% Refuse a non-clean run that could accidentally use cached files.
oldData = [dir(fullfile(rev,'data','**','*.mat')); ...
           dir(fullfile(rev,'data','*.mat'))];
oldResults = [dir(fullfile(rev,'results','**','*.csv')); ...
              dir(fullfile(rev,'results','*.csv'))];
assert(isempty(oldData) && isempty(oldResults), ...
    ['revision/data still contains MAT files or revision/results still contains CSV files. ' ...
     'Archive them and empty these two directories before running.']);

addpath(repo);
addpath(rev);
figdir = fullfile(rev,'figures');
if ~isfolder(figdir), mkdir(figdir); end
stamp = char(datetime('now','Format','yyyyMMdd_HHmmss'));
% Put temporary verification artifacts outside the repository tree.
checkDir = fullfile(tempdir, 'density_revision_checks', stamp);
logs = fullfile(checkDir, 'logs');
if ~isfolder(logs), mkdir(logs); end

% Archive old pictures before checking new figures (no silent deletion).
prior = dir(fullfile(figdir,'*.png'));
if ~isempty(prior)
    olddir = fullfile(checkDir,'figures_before_check');
    mkdir(olddir);
    for i=1:numel(prior)
        movefile(fullfile(figdir,prior(i).name),fullfile(olddir,prior(i).name));
    end
    fprintf('Moved %d existing PNGs to %s\n',numel(prior),olddir);
end

logfile = fullfile(logs,['revision_check_' stamp '.log']);
diary(logfile);
diary on;
closeDiary = onCleanup(@() diary('off')); %#ok<NASGU>
fprintf('Revision clean rebuild started: %s\n',datestr(now));
fprintf('Repository root: %s\nRevision directory: %s\n',repo,rev);

% Columns: {MATLAB script name, prerequisite names (comma separated)}.
% R14_figure_snow_threshold generates reviewer Figure R8 (distinct from FigS9).
steps = {
 'R01_cross_validation',                         ''
 'R02_snow_model_validation',                     ''
 'R03_winter_density_support',                    'R01_cross_validation,R02_snow_model_validation'
 'R07_colocated_predictor_offsets',              'R02_snow_model_validation'
 'R04_predictor_coverage',                       'R02_snow_model_validation'
 'R04d_satellite_predictor_coverage',            'R04_predictor_coverage,R07_colocated_predictor_offsets'
 'R11_joint_scale_transfer',                     'R07_colocated_predictor_offsets'
 'R14_snow_threshold_robustness',                 'R02_snow_model_validation,R07_colocated_predictor_offsets'
 'R14_figure_snow_threshold',                    'R14_snow_threshold_robustness'
 'R10_freeboard_slope_sensitivity',               'R02_snow_model_validation,R04_predictor_coverage,R07_colocated_predictor_offsets'
 'R16_CIRFA22_validation',                       'R01_cross_validation,R02_snow_model_validation,R07_colocated_predictor_offsets,R14_snow_threshold_robustness'
 'R17_piecewise_logic_figure',                   'R01_cross_validation'
 'R18_functional_forms_comparison',              'R01_cross_validation'
 'R01b_temperature_thickness_diagnostics',       'R01_cross_validation'
 'R19_snow_thickness_functional_forms_comparison','R02_snow_model_validation'
 'R20_snow_thickness_logic_figure',               'R01_cross_validation,R02_snow_model_validation'
 'R23_freeboard_breakpoint_diagnostic',           'R02_snow_model_validation,R07_colocated_predictor_offsets'
 'R25_thin_ice_freezeup_diagnostic',              ''
 'R26_annual_density_transition_tradeoff',       'R03_winter_density_support,R07_colocated_predictor_offsets'
 'R27_CS2_low_snow_low_freeboard_fraction',       'R07_colocated_predictor_offsets'
 'R28_density_transition_synthesis',             'R07_colocated_predictor_offsets'
 'R29_seasonal_date_predictor',                   'R02_snow_model_validation'
 'R32_geographic_residual_diagnostic',           'R01_cross_validation'
 'R33_satellite_density_baselines',              'R07_colocated_predictor_offsets'
 'R34_satellite_campaign_validation',            'R07_colocated_predictor_offsets'
 'R34b_satellite_threshold_validation',          'R07_colocated_predictor_offsets'
 'R35_February_density_floor_sensitivity',       ''
 'S07_predictor_coverage',                        'R04_predictor_coverage,R04d_satellite_predictor_coverage'
 'S08_satellite_density_comparison',             'R11_joint_scale_transfer'
 'S09_snow_threshold_sensitivity',                'R14_snow_threshold_robustness'
};

n=size(steps,1);
name = strings(n,1);
status = strings(n,1);
seconds = nan(n,1);
message = strings(n,1);
for i=1:n
    name(i)=string(steps{i,1});
    f = fullfile(rev,[char(name(i)) '.m']);
    prereq=string(steps{i,2});
    if strlength(prereq)>0
        req=split(prereq,',');
        missing=req(~ismember(req,name(status=="PASS")));
    else
        missing=strings(0,1);
    end
    if ~isfile(f)
        status(i)="MISSING"; message(i)="Script does not exist: " + f;
        fprintf('[%02d/%02d] MISSING  %s\n',i,n,name(i));
        continue
    elseif ~isempty(missing)
        status(i)="SKIPPED"; message(i)="Prerequisite did not pass: " + strjoin(missing,', ');
        fprintf('[%02d/%02d] SKIPPED  %s (%s)\n',i,n,name(i),message(i));
        continue
    end
    fprintf('\n[%02d/%02d] RUN %s\n',i,n,name(i));
    t=tic;
    try
        if name(i)=="R25_thin_ice_freezeup_diagnostic"
            % This is a script with 'clear', not a MATLAB function.
            % Execute in base workspace to protect runner-local variables.
            command = sprintf('run(''%s'')',strrep(f,'''',''''''));
            evalin('base',command);
        else
            feval(char(name(i)));
        end
        status(i)="PASS";
    catch ME
        status(i)="FAIL";
        message(i)=string(getReport(ME,'extended','hyperlinks','off'));
        fprintf(2,'FAILED %s\n%s\n',name(i),message(i));
    end
    seconds(i)=toc(t);
    fprintf('[%02d/%02d] %s: %s (%.1f s)\n',i,n,status(i),name(i),seconds(i));
    close all force;
end

report=table(name,status,seconds,message, ...
    'VariableNames',{'Script','Status','Seconds','Details'});
writetable(report,fullfile(logs,['revision_check_' stamp '.csv']));

want = ["R17_piecewise_logic.png", ...
        "R18_functional_forms_comparison.png", ...
        "R20_snow_thickness_logic.png", ...
        "R01b_temperature_thickness_diagnostics.png", ...
        "R28_density_transition_synthesis_year_round.png", ...
        "FigS7.png","FigS8.png","FigS9.png", ...
        "R14_snow_threshold_robustness.png"];
newFigs = dir(fullfile(figdir,'*.png'));
found = string({newFigs.name});
missingF = setdiff(want,found);
extraF = setdiff(found,want);

fprintf('\n=== CLEAN-REBUILD SUMMARY ===\n');
fprintf('Scripts PASS: %d / %d\n',sum(status=="PASS"),n);
fprintf('Scripts FAIL: %d; SKIPPED: %d; MISSING: %d\n', ...
    sum(status=="FAIL"),sum(status=="SKIPPED"),sum(status=="MISSING"));
fprintf('Expected PNGs: %d / %d\n',sum(ismember(want,found)),numel(want));
if ~isempty(missingF)
    fprintf(2,'Missing response figures: %s\n',strjoin(missingF,', '));
end
if ~isempty(extraF)
    fprintf(2,'Unexpected PNGs in revision/figures: %s\n',strjoin(extraF,', '));
end
fprintf('Detailed logs and status CSV: %s\n',logs);
if all(status=="PASS") && isempty(missingF) && isempty(extraF)
    fprintf('PASS: all retained analyses and required reviewer/supporting figures regenerated.\n');
else
    fprintf(2,'INCOMPLETE: review the FAILED/SKIPPED scripts or figure list.\n');
end
end
