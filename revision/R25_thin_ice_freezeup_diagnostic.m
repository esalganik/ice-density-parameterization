%% R25_thin_ice_freezeup_diagnostic.m
% Annual FYI density evolution and autumn transition.
%
% (a) Annual density evolution.
% (b) Density versus ice thickness.
% (c) Density versus snow thickness for thin FYI.
%
% Marker color: measured bulk ice temperature.
% Diamond: October-November observations.
% Filled markers: thin FYI.
% Open markers: thicker FYI.
%
% No temperature annotations, regression lines or model refitting.

clear;
clc;
close all;

%% 1. Settings

T_COLD  = -2.45;
HI_THIN = 0.80;
HS_LOW  = 0.05;
RHO_LOW = 890;

SAVE_FIG = true;

%% 2. Load observations

root = fileparts(mfilename('fullpath'));

if ~isfile(fullfile(root,'run_all.m'))
    root = fileparts(root);
end

file = fullfile(root,'data','final', ...
    'snow_model_matchups_with_models.mat');

assert(isfile(file), ...
    'Input file not found: %s',file);

S = load(file);
D = S.D;

fprintf('Loading: %s\n',file);

%% 3. Variables

dataset = string(D.dataset);
iceAge = upper(strtrim(string(D.ice_age)));

dates = D.date;

if ~isdatetime(dates)
    dates = datetime(dates);
end

dates = dates(:);

hi  = D.ice_thickness_m(:);
hs  = D.hs(:);
T   = D.temperature_C(:);
rho = D.density_lab_kgm3(:);

hs_cm = 100*hs;

m = month(dates);

%% 4. Select year-round Arctic FYI

valid = isfinite(hi) & hi > 0 & ...
        isfinite(hs) & hs >= 0 & ...
        isfinite(T) & T < 0 & ...
        isfinite(rho) & ...
        ~isnat(dates);

arctic = ~contains(dataset,'Svalbard', ...
    'IgnoreCase',true);

fyi = iceAge == "FYI";

q = valid & arctic & fyi;

thin  = q & hi <= HI_THIN;
thick = q & hi > HI_THIN;

autumn = ismember(m,[10 11]);
winterSpring = ismember(m,[12 1 2 3 4 5]);

warm = q & T > T_COLD;
cold = q & T <= T_COLD;

coldAutumn = cold & autumn;
coldLater = cold & winterSpring;

lowSnow = hs < HS_LOW;

mosaic = contains(dataset,'MOSAiC', ...
    'IgnoreCase',true);

nansen = contains(dataset,'Nansen', ...
    'IgnoreCase',true);

assert(any(q),'No valid Arctic FYI observations.');

fprintf('\n=== DATASET COVERAGE ===\n');
fprintf('All Arctic FYI: %d\n',sum(q));
fprintf('Thin FYI:       %d\n',sum(thin));
fprintf('Thicker FYI:    %d\n',sum(thick));

fprintf('\nWarm FYI:             %d\n',sum(warm));
fprintf('Cold autumn FYI:      %d\n',sum(coldAutumn));
fprintf('Cold winter-spring:   %d\n',sum(coldLater));

%% 5. Seasonal coordinate
% June-May annual cycle.
% Retain actual sampling day within each month.

seasonX = mod(m-6,12) + 1 + ...
    (day(dates)-0.5)./eomday(year(dates),m);

monthLabels = {'Jun','Jul','Aug','Sep', ...
               'Oct','Nov','Dec','Jan', ...
               'Feb','Mar','Apr','May'};

%% 6. Annual density statistics

groups = {
    'All Arctic FYI', q;
    'Warm FYI', warm;
    'Cold autumn FYI', coldAutumn;
    'Cold winter-spring FYI', coldLater;
    'Warm thin FYI', warm & thin;
    'Cold autumn thin FYI', coldAutumn & thin;
    'Cold winter-spring thin FYI', coldLater & thin;
    'Cold winter-spring thicker FYI', coldLater & thick
    };

fprintf('\n=== ANNUAL DENSITY EVOLUTION ===\n');

for k = 1:size(groups,1)

    print_group(groups{k,1},groups{k,2}, ...
        rho,hi,T,hs_cm);

end

%% 7. Density variability of thin low-snow ice

groupsSnow = {
    'Warm thin FYI', warm & thin;
    'Cold autumn thin FYI', coldAutumn & thin;
    'Cold winter-spring thin FYI', coldLater & thin
    };

fprintf('\n=== LOW-SNOW AMBIGUITY ===\n');

for k = 1:size(groupsSnow,1)

    fprintf('\n%s\n',groupsSnow{k,1});

    idx = groupsSnow{k,2};

    print_group('Snow <5 cm', ...
        idx & lowSnow,rho,hi,T,hs_cm);

    print_group('Snow >=5 cm', ...
        idx & ~lowSnow,rho,hi,T,hs_cm);

end

%% 8. Comparable cold snow-covered ice
% Descriptive comparison based on the observed
% autumn thickness range, not a fitted breakpoint.

comparable = cold & hs >= HS_LOW & ...
    hi >= 0.30 & hi <= 0.60;

fprintf('\n=== COMPARABLE COLD SNOW-COVERED FYI ===\n');

print_group('MOSAiC Oct-Nov', ...
    comparable & mosaic & autumn, ...
    rho,hi,T,hs_cm);

print_group('Nansen Legacy Dec-May', ...
    comparable & nansen & winterSpring, ...
    rho,hi,T,hs_cm);

print_group('All Arctic Dec-May', ...
    comparable & winterSpring, ...
    rho,hi,T,hs_cm);

%% 9. MOSAiC freeze-up sequence

idxMOS = find(q & mosaic & ...
    year(dates) == 2019 & ...
    ismember(m,[10 11 12]));

[~,order] = sort(dates(idxMOS));
idxMOS = idxMOS(order);

Freezeup = table( ...
    dates(idxMOS), ...
    hi(idxMOS), ...
    hs_cm(idxMOS), ...
    T(idxMOS), ...
    rho(idxMOS), ...
    'VariableNames', ...
    {'Date','Hi_m','Hs_cm', ...
     'Temperature_C','Density_kgm3'});

fprintf('\n=== MOSAiC FREEZE-UP SEQUENCE ===\n');

disp(Freezeup);

if numel(idxMOS) >= 2

    first = idxMOS(1);
    last = idxMOS(end);

    fprintf('Density change:     %+.1f kg m^-3\n', ...
        rho(last)-rho(first));

    fprintf('Thickness change:   %+.2f m\n', ...
        hi(last)-hi(first));

    fprintf('Temperature change: %+.1f C\n', ...
        T(last)-T(first));

    fprintf('Snow change:        %+.1f cm\n', ...
        hs_cm(last)-hs_cm(first));

end

%% 10. Individual low-snow observations

idx = thin & lowSnow;

LowSnowObservations = table( ...
    dataset(idx), ...
    dates(idx), ...
    hi(idx), ...
    hs_cm(idx), ...
    T(idx), ...
    rho(idx), ...
    'VariableNames', ...
    {'Dataset','Date','Hi_m','Hs_cm', ...
     'Temperature_C','Density_kgm3'});

LowSnowObservations = sortrows( ...
    LowSnowObservations,'Date');

fprintf('\n=== ALL THIN LOW-SNOW FYI ===\n');

disp(LowSnowObservations);

%% 11. Temperature colormap
% Continuous cold-to-warm color scale.
% The same scale is applied to every panel.

Tmin = min(-14,2*floor(min(T(q))/2));
Tmax = 0;

Tlim = [Tmin Tmax];

% Color anchors.
% Dark blue: coldest ice.
% Light blue: intermediate cold ice.
% Neutral: transition.
% Orange: warm ice.

anchorT = [Tmin -7 T_COLD 0];

anchorC = [
    0.12 0.28 0.58
    0.27 0.58 0.78
    0.64 0.66 0.67
    0.88 0.30 0.08
    ];

Tgrid = linspace(Tmin,Tmax,256);

cmap = interp1(anchorT,anchorC,Tgrid,'linear');

% Publication response uses no figure from this diagnostic.
% Set to true only for optional exploratory plotting.
makeExtraPlot = false;
if makeExtraPlot
%% 12. Figure layout

fig = figure( ...
    'Color','w', ...
    'Position',[80 50 1120 780]);

colormap(fig,cmap);

% Wide annual panel with two smaller panels below.
% Dedicated space on the right for the shared colorbar.

positions = [
    0.085 0.615 0.795 0.310
    0.085 0.155 0.360 0.335
    0.520 0.155 0.360 0.335
    ];

axs = gobjects(3,1);

for k = 1:3

    axs(k) = axes(fig, ...
        'Units','normalized', ...
        'Position',positions(k,:));

    hold(axs(k),'on');

    caxis(axs(k),Tlim);

end

ax1 = axs(1);
ax2 = axs(2);
ax3 = axs(3);

% Common density limits.
rhoLim = [
    5*floor((min(rho(q))-4)/5), ...
    5*ceil((max(rho(q))+4)/5)
    ];

rhoTicks = ceil(rhoLim(1)/10)*10:10:rhoLim(2);

hiMax = 0.5*ceil((max(hi(q))+0.05)/0.5);

snowMin = -0.5;

snowMax = max(25, ...
    5*ceil((max(hs_cm(thin))+1)/5));

cShade = [0.95 0.95 0.95];
cRef   = [0.72 0.72 0.72];

%% 13. Panel (a): annual density evolution
%
% Establish the seasonal context:
% summer density reduction, autumn transition,
% and relatively stable winter-spring density.

% October-November interval.
patch(ax1, ...
    [5 7 7 5], ...
    [rhoLim(1) rhoLim(1) ...
     rhoLim(2) rhoLim(2)], ...
    cShade, ...
    'EdgeColor','none', ...
    'HandleVisibility','off');

yline(ax1,RHO_LOW,'--', ...
    'Color',cRef, ...
    'LineWidth',0.8, ...
    'HandleVisibility','off');

draw_points(ax1,seasonX,rho,T,q,thin,autumn);

xlim(ax1,[1 13]);

xticks(ax1,1.5:12.5);
xticklabels(ax1,monthLabels);

xlabel(ax1,'Sampling month');
ylabel(ax1,'Ice density (kg m^{-3})');

%% 14. Panel (b): density versus ice thickness
%
% The temperature colors distinguish warm deteriorated
% ice from cold ice of comparable thickness.
%
% Autumn diamonds highlight observations collected
% during the seasonal freezing transition.

yline(ax2,RHO_LOW,'--', ...
    'Color',cRef, ...
    'LineWidth',0.8, ...
    'HandleVisibility','off');

xline(ax2,HI_THIN,':', ...
    'Color',cRef, ...
    'LineWidth',0.8, ...
    'HandleVisibility','off');

draw_points(ax2,hi,rho,T,q,thin,autumn);

xlim(ax2,[0 hiMax]);
xticks(ax2,0:0.5:hiMax);

xlabel(ax2,'Ice thickness (m)');
ylabel(ax2,'Ice density (kg m^{-3})');

%% 15. Panel (c): snow thickness of thin FYI
%
% Directly address the ambiguity of low snow:
% warm deteriorated ice versus cold growing ice.
%
% All temperatures are represented by marker color.
% No individual annotations or leader lines.

patch(ax3, ...
    [snowMin 100*HS_LOW ...
     100*HS_LOW snowMin], ...
    [rhoLim(1) rhoLim(1) ...
     rhoLim(2) rhoLim(2)], ...
    cShade, ...
    'EdgeColor','none', ...
    'HandleVisibility','off');

yline(ax3,RHO_LOW,'--', ...
    'Color',cRef, ...
    'LineWidth',0.8, ...
    'HandleVisibility','off');

draw_points(ax3,hs_cm,rho,T,thin,thin,autumn);

xlim(ax3,[snowMin snowMax]);
xticks(ax3,0:5:snowMax);

xlabel(ax3,'Snow thickness (cm)');
ylabel(ax3,'Ice density (kg m^{-3})');

%% 16. Common formatting

panelLabels = {'(a)','(b)','(c)'};

panelTitles = {
    sprintf('Arctic FYI (N = %d)',sum(q))
    ''
    sprintf('Thin FYI (N = %d)',sum(thin))
    };

for k = 1:3

    ax = axs(k);

    ylim(ax,rhoLim);
    yticks(ax,rhoTicks);

    set(ax, ...
        'FontName','Arial', ...
        'FontSize',11, ...
        'LineWidth',0.85, ...
        'TickDir','out', ...
        'TickLength',[0.009 0.009], ...
        'Box','on', ...
        'Layer','top');

    % Panel letter outside the upper-left corner.
    text(ax,0,1.035,panelLabels{k}, ...
        'Units','normalized', ...
        'HorizontalAlignment','left', ...
        'VerticalAlignment','bottom', ...
        'FontWeight','bold', ...
        'FontSize',13, ...
        'Clipping','off');

    if ~isempty(panelTitles{k})

        text(ax,0.5,1.035,panelTitles{k}, ...
            'Units','normalized', ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','bottom', ...
            'FontSize',11, ...
            'Clipping','off');

    end

end

linkaxes(axs,'y');

%% 17. Shared temperature colorbar

cb = colorbar(ax3,'eastoutside');

cb.Units = 'normalized';

cb.Ticks = Tmin:2:Tmax;

cb.FontName = 'Arial';
cb.FontSize = 11;
cb.LineWidth = 0.8;

cb.Label.String = ...
    'Bulk ice temperature (^{\circ}C)';

cb.Label.FontSize = 12;
cb.Label.Interpreter = 'tex';

% Shared vertical colorbar.
cb.Position = [0.910 0.155 0.017 0.770];

%% 18. Shared marker legend
% Neutral legend symbols explain shape and fill.
% Actual temperature is communicated only by colorbar.

cLegend = [0.40 0.40 0.40];

h1 = plot(ax1,nan,nan,'o', ...
    'MarkerFaceColor',cLegend, ...
    'MarkerEdgeColor',cLegend, ...
    'MarkerSize',6, ...
    'LineStyle','none');

h2 = plot(ax1,nan,nan,'o', ...
    'MarkerFaceColor','none', ...
    'MarkerEdgeColor',cLegend, ...
    'MarkerSize',6, ...
    'LineWidth',1.0, ...
    'LineStyle','none');

h3 = plot(ax1,nan,nan,'d', ...
    'MarkerFaceColor',cLegend, ...
    'MarkerEdgeColor',cLegend, ...
    'MarkerSize',7, ...
    'LineStyle','none');

lgd = legend(ax1,[h1 h2 h3], ...
    {'Thin FYI: h_i \leq 0.8 m', ...
     'Thicker FYI: h_i > 0.8 m', ...
     'October-November'}, ...
    'Orientation','horizontal', ...
    'NumColumns',3, ...
    'Location','southoutside', ...
    'FontName','Arial', ...
    'FontSize',11, ...
    'Interpreter','tex', ...
    'Box','off');

lgd.AutoUpdate = 'off';
lgd.Units = 'normalized';

lgd.Position = [0.14 0.025 0.69 0.050];

% Restore original axes positions after creating
% the legend and colorbar.

for k = 1:3

    axs(k).Position = positions(k,:);

end

cb.Position = [0.910 0.155 0.017 0.770];

drawnow;

%% 19. Export

if SAVE_FIG

    outDir = fullfile(root,'revision','figures');

    if ~exist(outDir,'dir')
        mkdir(outDir);
    end

    outFile = fullfile(outDir, ...
        'R25_annual_FYI_thermal_transition.png');

    exportgraphics(fig,outFile,'Resolution',300);

    fprintf('\nSaved: %s\n',outFile);

end
end

fprintf('\nDiagnostic completed.\n');

%% =========================================================
% Local functions
% ==========================================================

function draw_points(ax,x,y,T,q,thin,autumn)
% Color: measured bulk temperature.
% Shape: sampling period.
% Fill: ice thickness category.
%
% Plot thicker observations first, then thin ice,
% followed by autumn observations.

    msThick = 36;
    msThin = 42;
    msAutumn = 60;

    % Thicker ice outside October-November.
    idx = q & ~thin & ~autumn;

    scatter(ax,x(idx),y(idx),msThick,T(idx),'o', ...
        'MarkerFaceColor','none', ...
        'MarkerEdgeColor','flat', ...
        'LineWidth',1.15, ...
        'HandleVisibility','off');

    % Thin ice outside October-November.
    idx = q & thin & ~autumn;

    scatter(ax,x(idx),y(idx),msThin,T(idx),'o', ...
        'MarkerFaceColor','flat', ...
        'MarkerEdgeColor','flat', ...
        'LineWidth',0.5, ...
        'HandleVisibility','off');

    % Thicker October-November ice, if present.
    idx = q & ~thin & autumn;

    scatter(ax,x(idx),y(idx),msAutumn,T(idx),'d', ...
        'MarkerFaceColor','none', ...
        'MarkerEdgeColor','flat', ...
        'LineWidth',1.25, ...
        'HandleVisibility','off');

    % Thin October-November ice.
    idx = q & thin & autumn;

    scatter(ax,x(idx),y(idx),msAutumn,T(idx),'d', ...
        'MarkerFaceColor','flat', ...
        'MarkerEdgeColor',[0.20 0.20 0.20], ...
        'LineWidth',0.6, ...
        'HandleVisibility','off');

end

function print_group(label,q,rho,hi,T,hs_cm)

    n = sum(q);

    if n == 0

        fprintf('%s: N = 0\n\n',label);
        return;

    end

    if n > 1
        sd = std(rho(q));
    else
        sd = NaN;
    end

    fprintf(['%s:\n' ...
        '  N = %d\n' ...
        '  Density = %.1f +/- %.1f kg m^-3\n' ...
        '  Density range = %.0f-%.0f kg m^-3\n' ...
        '  Mean thickness = %.2f m\n' ...
        '  Mean temperature = %.1f C\n' ...
        '  Mean snow thickness = %.1f cm\n\n'], ...
        label,n,mean(rho(q)),sd, ...
        min(rho(q)),max(rho(q)), ...
        mean(hi(q)),mean(T(q)),mean(hs_cm(q)));

end