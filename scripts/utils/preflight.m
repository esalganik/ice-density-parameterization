function preflight(mode,scope)
% Check external dependencies before starting expensive processing.
if nargin<1, mode='cached'; end
if nargin<2, scope='all'; end
p=setup_repo();
files={fullfile(p.colormapDir,'lipari.mat'),fullfile(p.colormapDir,'buda.mat'), ...
    fullfile(p.colormapDir,'grayC.mat')};
folders={};
if strcmpi(mode,'cached')
    files{end+1}=fullfile(p.root,'data','cached','snow_model_matchups_with_models.mat');
elseif strcmpi(mode,'reuse')
    files{end+1}=fullfile(p.root,'data','final','snow_model_matchups_with_models.mat');
end
funcs={'m_proj','m_etopo2','m_gshhs_i','m_scatter','m_contfbar','lsqnonlin'};
if strcmpi(mode,'rebuild')
    raw={'sea-ice_cores_density_PS149.tab','GoNorth1_icecores.tab', ...
        'MOSAiC_MCS_FYI_sea_ice.tab','MOSAiC_MCS_SYI_sea_ice.tab', ...
        'MOSAiC_MCS_sea_ice_leg5.tab','NL_density.xlsx'};
    files=[files,cellfun(@(x)fullfile(p.rawDir,x),raw,'UniformOutput',false)];
    folders=[folders,{fullfile(p.rawDir,'SUDARCO'),fullfile(p.rawDir,'Svalbard')}];
    years={'01Aug1980-31Jul2018','01Aug2018-31Jul2021', ...
        '01Aug2021-31Jul2022','01Aug2022-31Jul2023'};
    for v={'snod','sden'}
        files{end+1}=fullfile(p.era5Dir,sprintf('SM_%s_ERA5_01Aug1980-31Jul2021_v01.nc',v{1}));
        for k=1:numel(years)
            files{end+1}=fullfile(p.merraDir,sprintf('SM_%s_MERRA2_ease_%s.nc',v{1},years{k}));
        end
    end
    funcs=[funcs,{'projcrs','projinv'}];
end
if strcmpi(scope,'all')
    files=[files,{fullfile(p.rawDir,'MOSAiC_coring_freeboards.xlsx'), ...
        fullfile(p.cs2Monthly,'uit_sit_v2northpolarstereo_80km_feb_2011-2023_v3p0.nc'), ...
        fullfile(p.cs2Monthly,'uit_sit_v2northpolarstereo_80km_jul_2011-2023_v3p0.nc')}];
    folders=[folders,{fullfile(p.rawDir,'ridges'),p.cs2Biweekly}];
    funcs=[funcs,{'ncpolarm','viridis','inpaint_nans'}];
end
missing=[files(~cellfun(@isfile,files)),folders(~cellfun(@isfolder,folders)), ...
    funcs(cellfun(@(x)isempty(which(x)),funcs))];
if strcmpi(scope,'all') && isempty(dir(fullfile(p.cs2Biweekly,'**','*_v2p0.nc')))
    missing{end+1}=[p.cs2Biweekly ' (no *_v2p0.nc files)'];
end
if ~isempty(missing)
    error('R1:MissingInputs','Missing R1 dependencies:\n%s',strjoin(missing,newline));
end
fprintf('External paths and listed helper functions found.\n');
fprintf('M_Map bathymetry/coastline file contents and NetCDF variables are checked during execution.\n');
end
