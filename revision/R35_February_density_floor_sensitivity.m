
function R35_February_density_floor_sensitivity(yearRange)
% R35 - February density-floor sensitivity of sea-ice thickness
% and volume derived from CryoSat-2 V2.0 biweekly products.
%
% PURPOSE
% Quantify the density-only effect of imposing minimum
% S2026 density values of 885, 890, 895 and 900 kg/m3.
%
% This is NOT a proposed parameterization modification.
% Low February density is not assumed to be erroneous.
% No satellite freeboard, snow, SIC or thickness is corrected.
%
% DOMAIN
% February 2011-2023 by default.
% Native CS2 80-km grid, latitude >=50 N, SIC >=15%.
% Area = physical grid-cell area * SIC fraction.
% Each retrieval is weighted by its time_interval.
%
% THICKNESS SENSITIVITY
% The product's existing thickness and density define a
% reference hydrostatic numerator:
%
% K = hi_product * (rho_water - rho_product).
%
% The same K is used for S2026 and each alternative:
%
% hi = K / (rho_water - rho_S2026).
%
% Thus the floor effect isolates ice density at fixed K.
% It is NOT a complete new satellite thickness retrieval.
%
% Outputs:
% revision/results/R35_February_summary.csv
% revision/results/R35_February_yearly.csv
% revision/results/R35_February_intervals.csv
% revision/figures/R35_February_density_floor.png

if nargin<1 || isempty(yearRange)
    yearRange = 2011:2023;
end

yearRange = unique(yearRange(:)');

rhoWater = 1024;
rhoFloors = [885 890 895 900];
sicMin = 15;

% Main diagnostic regime, matching the R27 analysis.
snowCut = 0.09;
fbCut = 0.10;

root = fileparts(mfilename('fullpath'));
repoRoot = fileparts(root);

addpath(repoRoot);
paths = repo_paths(repoRoot);

cs2Dir = paths.cs2Biweekly;
res = fullfile(root,'results');
figdir = fullfile(root,'figures');

if ~isfolder(res), mkdir(res); end
if ~isfolder(figdir), mkdir(figdir); end

assert(isfolder(cs2Dir), ...
    'Missing CryoSat-2 directory: %s',cs2Dir);

% ----------------------------------------------------------
% 1. Discover February biweekly retrieval files
% ----------------------------------------------------------

files = dir(fullfile(cs2Dir,'**','*_v2p0.nc'));

dates = NaT(numel(files),1);

for k = 1:numel(files)

    tok = regexp(files(k).name, ...
        '_(\d{8})_v2p0\.nc$', ...
        'tokens','once');

    if ~isempty(tok)
        dates(k) = datetime(tok{1}, ...
            'InputFormat','yyyyMMdd');
    end

end

use = ~isnat(dates) & ...
    month(dates)==2 & ...
    ismember(year(dates),yearRange);

files = files(use);
dates = dates(use);

[dates,ix] = sort(dates);
files = files(ix);

assert(~isempty(files), ...
    'No February CS2 V2.0 files found.');

assert(numel(unique(dates))==numel(dates), ...
    'Duplicate retrieval dates.');

fprintf('\nR35: February density-floor sensitivity\n');
fprintf('Files found: %d\n',numel(files));
fprintf('Years: %d-%d\n', ...
    min(yearRange),max(yearRange));

for yr = yearRange
    nf = nnz(year(dates)==yr);

    if nf~=2
        warning('%d: %d February files; expected 2.', ...
            yr,nf);
    end
end

% ----------------------------------------------------------
% 2. Geographic grid and physical cell area
% ----------------------------------------------------------

fn = fullfile(files(1).folder,files(1).name);

lat = double(ncread(fn,'latitude'));
lon = double(ncread(fn,'longitude'));

area_km2 = physical_area(lat,lon);

geo = isfinite(area_km2) & ...
    lat>=50 & lat<=90;

% ----------------------------------------------------------
% 3. Accumulate statistics
% ----------------------------------------------------------

floorValues = [NaN rhoFloors];

% NaN represents the unchanged published S2026 model.
nf = numel(floorValues);
nfiles = numel(files);

% Per-file aggregate rows for all valid ice and the
% low-snow/low-freeboard diagnostic subset.
Interval = table();

for k = 1:nfiles

    fn = fullfile(files(k).folder,files(k).name);

    assert(isequaln(double(ncread(fn,'latitude')),lat) ...
        && isequaln(double(ncread(fn,'longitude')),lon), ...
        'Grid changed in %s.',fn);

    hf = readgrid(fn,'sea_ice_freeboard',size(lat));
    hs = readgrid(fn,'snow_depth',size(lat));

    sic = readgrid(fn,'sea_ice_concentration',size(lat));

    hiProduct = readgrid(fn, ...
        'sea_ice_thickness',size(lat));

    rhoProduct = readgrid(fn, ...
        'sea_ice_density',size(lat));

    dt = double(ncread(fn,'time_interval'));

    assert(isscalar(dt) && isfinite(dt) && dt>0, ...
        'Invalid time_interval in %s.',fn);

    base = geo & ...
        isfinite(sic) & sic>=sicMin & sic<=100;

    % Use identical valid cells for every alternative.
    ok = base & ...
        isfinite(hf) & ...
        isfinite(hs) & hs>=0 & ...
        isfinite(hiProduct) & hiProduct>0 & ...
        isfinite(rhoProduct) & ...
        rhoProduct>0 & rhoProduct<rhoWater;

    assert(any(ok(:)), ...
        'No valid retrieval cells in %s.',fn);

    % SIC-weighted ice area (km2).
    cellArea = area_km2(ok).*sic(ok)/100;

    % Extract common valid vectors.
    f = hf(ok);
    s = hs(ok);
    hp = hiProduct(ok);
    rp = rhoProduct(ok);

    % Published S2026 density: exact R27 branch formula.
    rho0 = s2026_density(f,s);

    assert(all(isfinite(rho0) & rho0<rhoWater), ...
        'Invalid S2026 density.');

    % Fixed hydrostatic numerator from native CS2 product.
    K = hp.*(rhoWater-rp);

    assert(all(isfinite(K) & K>0), ...
        'Invalid hydrostatic numerator.');

    % Published S2026 reference thickness.
    h0 = K./(rhoWater-rho0);

    % Diagnostic low-snow/low-freeboard regime.
    inRegime = s<snowCut & f<fbCut;

    masks = {true(size(f)),inRegime};
    regions = ["All valid ice", ...
               "Low snow and freeboard"];

    for r = 1:numel(masks)

        reg = masks{r};

        areaReg = cellArea(reg);
        rhoReg = rho0(reg);
        hReg = h0(reg);
        KReg = K(reg);

        % Time-weighted ice area in km2 days.
        areaTime = sum(areaReg)*dt;

        % Reference ice volume-time in km3 days.
        volumeTime0 = ...
            sum(areaReg.*hReg)/1000*dt;

        for j = 1:nf

            floorValue = floorValues(j);

            if isnan(floorValue)
                rhoNew = rhoReg;
                name = "Published";
            else
                rhoNew = max(rhoReg,floorValue);
                name = "Floor" + string(floorValue);
            end

            % Never change the numerator or satellite inputs.
            hNew = KReg./(rhoWater-rhoNew);

            % EXACT density-only thickness difference.
            deltaH = hNew-hReg;

            volumeTimeNew = ...
                sum(areaReg.*hNew)/1000*dt;

            volumeChange = ...
                volumeTimeNew-volumeTime0;

            affected = rhoReg<floorValue;

            if isnan(floorValue)
                affected = false(size(rhoReg));
            end

            if isempty(rhoReg)
                meanDensity = NaN;
                meanThickness = NaN;
                meanDeltaH = NaN;
                affectedArea = 0;
            else
                totalArea = sum(areaReg);

                meanDensity = ...
                    sum(areaReg.*rhoReg)/totalArea;

                meanThickness = ...
                    sum(areaReg.*hReg)/totalArea;

                meanDeltaH = ...
                    sum(areaReg.*deltaH)/totalArea;

                affectedArea = sum(areaReg(affected));
            end

            if volumeTime0>0
                pctChange = ...
                    100*volumeChange/volumeTime0;
            else
                pctChange = NaN;
            end

            row = table( ...
                dates(k),string(files(k).name), ...
                year(dates(k)), ...
                dt,regions(r),name, ...
                floorValue,nnz(reg), ...
                areaTime,volumeTime0, ...
                volumeTimeNew,volumeChange, ...
                pctChange, ...
                affectedArea*dt, ...
                meanDensity,meanThickness,meanDeltaH, ...
                'VariableNames',{ ...
                'Date','File','Year','IntervalDays', ...
                'Region','Model','Floor_kgm3', ...
                'NCells','AreaTime_km2_days', ...
                'BaselineVolumeTime_km3_days', ...
                'ScenarioVolumeTime_km3_days', ...
                'DeltaVolumeTime_km3_days', ...
                'DeltaVolume_pct', ...
                'AffectedAreaTime_km2_days', ...
                'MeanPublishedDensity_kgm3', ...
                'MeanPublishedThickness_m', ...
                'MeanThicknessChange_m'});

            Interval = [Interval;row]; %#ok<AGROW>

        end
    end

    if mod(k,5)==0 || k==nfiles
        fprintf('Processed %d/%d files.\n',k,nfiles);
    end

end

% ----------------------------------------------------------
% 4. Yearly and pooled aggregation
% ----------------------------------------------------------

Yearly = table();
Summary = table();

regions = unique(Interval.Region,'stable');
models = unique(Interval.Model,'stable');
years = unique(Interval.Year);

for r = 1:numel(regions)

    for j = 1:numel(models)

        for yi = 1:numel(years)

            u = Interval.Region==regions(r) & ...
                Interval.Model==models(j) & ...
                Interval.Year==years(yi);

            row = aggregate_rows(Interval(u,:));

            row.Region = regions(r);
            row.Model = models(j);
            row.Year = years(yi);

            Yearly = [Yearly;row]; %#ok<AGROW>

        end

        u = Interval.Region==regions(r) & ...
            Interval.Model==models(j);

        row = aggregate_rows(Interval(u,:));

        row.Region = regions(r);
        row.Model = models(j);
        row.Year = NaN;

        Summary = [Summary;row]; %#ok<AGROW>

    end
end

% ----------------------------------------------------------
% 5. Save all tables
% ----------------------------------------------------------

writetable(Interval,fullfile(res, ...
    'R35_February_intervals.csv'));

writetable(Yearly,fullfile(res, ...
    'R35_February_yearly.csv'));

writetable(Summary,fullfile(res, ...
    'R35_February_summary.csv'));

fprintf('\n=== FEBRUARY: ALL VALID ICE ===\n');

disp(Summary(Summary.Region=="All valid ice",:));

fprintf('\n=== FEBRUARY: LOW-SNOW/LOW-FREEBOARD ===\n');

disp(Summary( ...
    Summary.Region=="Low snow and freeboard",:));

% ----------------------------------------------------------
% 6. Compact diagnostic figure
% ----------------------------------------------------------

allIce = Summary( ...
    Summary.Region=="All valid ice" & ...
    Summary.Model~="Published",:);

lowRegime = Summary( ...
    Summary.Region=="Low snow and freeboard" & ...
    Summary.Model~="Published",:);

% Recover floor values from scenario names.
allIce.Floor_kgm3 = str2double( ...
    erase(allIce.Model,"Floor"));

lowRegime.Floor_kgm3 = str2double( ...
    erase(lowRegime.Model,"Floor"));

[~,order] = sort(allIce.Floor_kgm3);
allIce = allIce(order,:);

[~,order] = sort(lowRegime.Floor_kgm3);
lowRegime = lowRegime(order,:);

% Publication response uses no figure from this diagnostic.
% Set to true only for optional exploratory plotting.
makeExtraPlot = false;
if makeExtraPlot
fig = figure('Color','w', ...
    'Position',[100 100 1100 450], ...
    'Visible','off');

tiledlayout(1,2, ...
    'TileSpacing','compact','Padding','compact');

nexttile;
bar(allIce.Floor_kgm3, ...
    allIce.DeltaVolume_pct);

xlabel('Minimum density (kg m^{-3})');
ylabel('February volume change (%)');
title('(a) All valid ice');
box on;

nexttile;
bar(lowRegime.Floor_kgm3, ...
    lowRegime.AffectedArea_pct);

xlabel('Minimum density (kg m^{-3})');
ylabel('Affected ice area (%)');
title('(b) Low-snow/low-freeboard ice');
box on;

exportgraphics(fig, ...
    fullfile(figdir, ...
    'R35_February_density_floor.png'), ...
    'Resolution',300);

close(fig);
end

fprintf('\nR35 completed.\n');
fprintf('All comparisons use a fixed hydrostatic numerator.\n');
fprintf(['Results are sensitivity estimates, not measured ' ...
    'retrieval errors.\n']);

end

% ==========================================================
% Original S2026 density model, consistent with R27 and R07
% ==========================================================

function rho = s2026_density(f,hSnow)

f = max(f,0);

% Snow-free branch.
low = 865+125*min(f,0.28);

% Snow-covered branch.
high = 911-20*max(f-0.20,0);

% Published satellite snow threshold: 9 cm.
w = min(max(hSnow/0.09,0),1);

rho = (1-w).*low+w.*high;

end

% ==========================================================
% Aggregate intervals without counting repeated grid cells
% as independent spatial observations.
% ==========================================================

function R = aggregate_rows(T)

areaTime = sum(T.AreaTime_km2_days);
baseVolumeTime = ...
    sum(T.BaselineVolumeTime_km3_days);
newVolumeTime = ...
    sum(T.ScenarioVolumeTime_km3_days);

change = newVolumeTime-baseVolumeTime;

affectedAreaTime = ...
    sum(T.AffectedAreaTime_km2_days);

if areaTime>0
    affectedPct = 100*affectedAreaTime/areaTime;
    meanDeltaH = 1000*change/areaTime;
else
    affectedPct = NaN;
    meanDeltaH = NaN;
end

if baseVolumeTime>0
    changePct = 100*change/baseVolumeTime;
else
    changePct = NaN;
end

% Divide volume-time by total represented days,
% preserving time weights from each biweekly interval.
dt = sum(T.IntervalDays);

if dt>0
    meanBaselineVolume = baseVolumeTime/dt;
    meanScenarioVolume = newVolumeTime/dt;
else
    meanBaselineVolume = NaN;
    meanScenarioVolume = NaN;
end

R = table( ...
    height(T),areaTime,baseVolumeTime, ...
    newVolumeTime,change,changePct, ...
    affectedAreaTime,affectedPct, ...
    meanDeltaH,meanBaselineVolume,meanScenarioVolume, ...
    'VariableNames',{'NFiles', ...
    'AreaTime_km2_days', ...
    'BaselineVolumeTime_km3_days', ...
    'ScenarioVolumeTime_km3_days', ...
    'DeltaVolumeTime_km3_days', ...
    'DeltaVolume_pct', ...
    'AffectedAreaTime_km2_days', ...
    'AffectedArea_pct', ...
    'MeanThicknessChange_m', ...
    'MeanBaselineVolume_km3', ...
    'MeanScenarioVolume_km3'});

end

% ==========================================================
% NetCDF grid reader
% ==========================================================

function x = readgrid(fn,var,sz)

x = double(ncread(fn,var));

assert(isequal(size(x),sz), ...
    'Unexpected dimensions for %s in %s.',var,fn);

end

% ==========================================================
% Physical grid-cell area, same method as R27.
% WGS84 polar stereographic, nominal 80-km grid.
% ==========================================================

function A = physical_area(lat,lon)

a = 6378.137;
e = sqrt(6.6943799901413165e-3);

phi = deg2rad(min(lat,89.999999));
phic = deg2rad(70);

tc = tan(pi/4-phic/2)/ ...
    ((1-e*sin(phic))/(1+e*sin(phic)))^(e/2);

mc = cos(phic)/sqrt(1-e^2*sin(phic)^2);

t = tan(pi/4-phi/2)./ ...
    ((1-e*sin(phi))./(1+e*sin(phi))).^(e/2);

m = cos(phi)./sqrt(1-e^2*sin(phi).^2);

r = a*mc/tc.*t;
k = r./(a*m);

A = (80./k).^2;

A(~isfinite(lat)|~isfinite(lon)| ...
    lat<0|lat>90) = NaN;

end
