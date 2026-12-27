function T = CIRFA22_processing(repoRoot)
%% A01: Import finalized CIRFA22 core dataset
% Import core-averaged properties directly from the CIRFA22 NetCDF.
% No recalculation, averaging, weighting or exclusions.
% Filtering and snow-model matchups are performed in A02.

% Called by the main processing chain.

dataDir = fullfile(repoRoot,'data','raw','CIRFA22');
outputDir = fullfile(repoRoot,'data','processed');

ncFile = fullfile(dataDir,'ExportCoreData.nc');
assert(isfile(ncFile),'Missing input file: %s',ncFile);

if ~isfolder(outputDir)
    mkdir(outputDir);
end

%% Import all scientific variables

info = ncinfo(ncFile);
n = numel(ncread(ncFile,'core_id'));

new_core_overview = table();

for i = 1:numel(info.Variables)

    name = info.Variables(i).Name;
    x = ncread(ncFile,name);

    if strcmp(name,'date')

        % Seconds since 1970-01-01.
        x = datetime(1970,1,1) + seconds(double(x(:)));

    elseif ischar(x)

        % NetCDF character arrays: observations x string length.
        assert(size(x,1)==n, ...
            'Unexpected string dimensions: %s',name);

        x = strip(string(cellstr(x)));

    elseif isnumeric(x)

        x = double(x(:));

    end

    assert(numel(x)==n, ...
        'Unexpected number of observations: %s',name);

    new_core_overview.(name) = x;

end

%% Preserve descriptive core identifiers

% Core names corresponding to the published CIRFA22 core IDs.
coreNames = [
    "024A Site 1"
    "024B Site 2"
    "024C Site 3"
    "NPI0801"
    "AWI0901"
    "034A to IMB"
    "034A Site 5"
    "FMI0705"
    "038A Site 7"
    "045 Site 8"
    "047 Site 10"
    ];

assert(n==11,'Expected eleven CIRFA22 cores.');

assert(isequal(sort(new_core_overview.core_id),(1:11)'), ...
    'Unexpected CIRFA22 core IDs.');

new_core_overview.core = ...
    coreNames(new_core_overview.core_id);

%% Compatibility with the previous analysis

% Field freeboard derived from reported thickness and draft.
new_core_overview.freeboard_m = ...
    new_core_overview.ice_thickness_m - ...
    new_core_overview.ice_draft_m;

assert(all(new_core_overview.dataset=="CIRFA22"), ...
    'Unexpected dataset identifier.');

%% Export imported core properties

disp(new_core_overview(:,{ ...
    'core','ice_age','ice_thickness_m','snow_thickness_m', ...
    'temperature_C','density_lab_kgm3', ...
    'density_insitu_connected_kgm3', ...
    'density_insitu_disconnected_kgm3'}));

writetable(new_core_overview, ...
    fullfile(outputDir,'CIRFA22_overview.xlsx'));

save(fullfile(outputDir,'CIRFA22_overview.mat'), ...
    'new_core_overview');

fprintf('\nImported %d CIRFA22 cores from NetCDF.\n',n);

fprintf('Cores with temperature: %d\n', ...
    nnz(isfinite(new_core_overview.temperature_C)));

fprintf('Cores with snow depth: %d\n', ...
    nnz(isfinite(new_core_overview.snow_thickness_m)));

fprintf('Cores with connected in-situ density: %d\n', ...
    nnz(isfinite(new_core_overview.density_insitu_connected_kgm3)));

fprintf('Cores with disconnected in-situ density: %d\n', ...
    nnz(isfinite(new_core_overview.density_insitu_disconnected_kgm3)));
% Apply exactly the A02 selection and in-situ-density convention.
keep=isfinite(new_core_overview.snow_thickness_m) & isfinite(new_core_overview.temperature_C);
T=new_core_overview(keep,:);
assert(height(T)==9,'Expected nine retained CIRFA22 cores.');
T.density_insitu_connected_kgm3=nan(height(T),1);
T.density_insitu_disconnected_kgm3=nan(height(T),1);
assert(all(~isnat(T.date)&isfinite(T.lat_degN)&isfinite(T.lon_degE)), ...
    'Invalid CIRFA22 date or coordinates.');
assert(all(T.temperature_C<0 & T.ice_thickness_m>0 & isfinite(T.density_lab_kgm3)));
save(fullfile(outputDir,'Summary_CIRFA22.mat'),'T');
end
