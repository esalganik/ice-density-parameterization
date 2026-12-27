function p = repo_paths(repoRoot)
% Repository-local input paths. All generated outputs remain in repoRoot.
if nargin == 0
    repoRoot = fileparts(mfilename('fullpath'));
end

p.root = repoRoot;

p.rawDir       = fullfile(repoRoot,'data','raw');
p.era5Dir      = fullfile(repoRoot,'data','model','ERA5');
p.merraDir     = fullfile(repoRoot,'data','model','MERRA2');
p.cs2Monthly   = fullfile(repoRoot,'data','cs2');
p.cs2Biweekly  = fullfile(repoRoot,'data','cs2_biweekly');
p.colormapDir  = fullfile(repoRoot,'data','colormaps');
p.externalDir  = fullfile(repoRoot,'external');

% Optional machine-specific overrides.
if isfile(fullfile(repoRoot,'local_paths.m'))
    p = local_paths(p);
end
end