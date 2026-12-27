function paths = setup_repo()
% Add only the R1 source and the configured original third-party dependencies.
% This helper lives in <repo>/scripts/utils/.
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
assert(isfile(fullfile(root,'run_all.m')), 'R1 repository root not found.');
addpath(root);
paths=repo_paths(root);
if isfolder(paths.externalDir), addpath(genpath(paths.externalDir)); end
if isfield(paths,'extraPaths')
    for k=1:numel(paths.extraPaths)
        addpath(genpath(paths.extraPaths{k}));
    end
end
% R1 code takes precedence over any original versions already on the path.
addpath(genpath(fullfile(root,'scripts')),'-begin');
for d={'data/processed','data/final','figures','results'}
    folder=fullfile(root,d{1});
    if ~isfolder(folder), mkdir(folder); end
end
end
