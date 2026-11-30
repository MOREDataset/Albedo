%% ALASKA LEVEL-2 ECOREGIONS | ORTHOGRAPHIC GLOBE + FILLED ALASKA MAP
% Requires: Mapping Toolbox; MATLAB R2020a+ for exportgraphics.
% If the ecoregions shapefile is not EPSG:3338, also requires GDAL's
% 'ogr2ogr' on your PATH (or pre-reproject the file in QGIS).
%
% The left panel uses a built-in orthographic globe and landareas.shp.
% Both panels use local data; no web basemap download is required.
%
% Output: Alaska_Level2_Ecoregions_TwoPanel.png and .pdf (vector)

clear; clc; close all;

% 1. Files and map settings
root = 'C:\Users\aymane.ahajjam\Desktop\Albedo';
shpFile = fullfile(root, 'data', 'ecoregions_simplified', ...
    'ecoregions_simplified.shp');
outFile = fullfile(root, 'paper', 'figures', 'Alaska_Level2_Ecoregions_TwoPanel.png');
outPdf  = fullfile(root, 'paper', 'figures', 'Alaska_Level2_Ecoregions_TwoPanel.pdf');

mapCRS = projcrs(3338);  % NAD83 / Alaska Albers (meters)

assert(isfile(shpFile), 'Ecoregions shapefile not found: %s', shpFile);

% 2. Alaska state boundary (installed with MATLAB Mapping Toolbox)
statesPath = which('usastatehi.shp');
assert(~isempty(statesPath), ...
    'Could not find Mapping Toolbox file usastatehi.shp.');

states = shaperead(statesPath, 'UseGeoCoords', true);
isAK = strcmpi(strtrim(string({states.Name})), 'Alaska');
assert(nnz(isAK) == 1, 'Expected exactly one Alaska state polygon.');
AK = states(isAK);

% For projected map, express the western Aleutians continuously westward.
latAK = double(AK.Lat(:).');
lonAK = double(AK.Lon(:).');
lonProjected = lonAK;
lonProjected(lonProjected > 0) = lonProjected(lonProjected > 0) - 360;
[xAK, yAK] = projfwd(mapCRS, latAK, lonProjected);
alaskaPoly = polyshape(xAK, yAK, 'Simplify', true);
assert(alaskaPoly.NumRegions > 0, 'Alaska boundary is invalid.');

% Extent of Alaska including offshore islands.
xFinite = xAK(isfinite(xAK));
yFinite = yAK(isfinite(yAK));
xlimAK = [min(xFinite), max(xFinite)];
ylimAK = [min(yFinite), max(yFinite)];
xPad = 0.035 * diff(xlimAK);
yPad = 0.035 * diff(ylimAK);

% 3. Load Level-2 ecoregions in EPSG:3338
srcInfo = shapeinfo(shpFile);
srcCRS = srcInfo.CoordinateReferenceSystem;
assert(~isempty(srcCRS), ...
    'Ecoregion shapefile has no recognized CRS. Check its .prj file.');

if ~isequal(srcCRS, mapCRS)
    % Crucial when source CRS is NAD27: let GDAL/PROJ handle datum changes
    % and source units; do not perform a raw projinv/projfwd conversion.
    [shpDir, shpBase] = fileparts(shpFile);
    projectedFile = fullfile(shpDir, [shpBase '_EPSG3338.shp']);
    hasProjectedCopy = false;
    if isfile(projectedFile)
        projectedCRS = shapeinfo(projectedFile).CoordinateReferenceSystem;
        hasProjectedCopy = ~isempty(projectedCRS) && ...
            isequal(projectedCRS, mapCRS);
    end
    if ~hasProjectedCopy
        cmd = sprintf(['ogr2ogr -overwrite -f "ESRI Shapefile" ' ...
            '-t_srs EPSG:3338 "%s" "%s"'], projectedFile, shpFile);
        [status, msg] = system(cmd);
        assert(status == 0, ['Reprojection failed. Install GDAL ' ...
            '(ogr2ogr), or export to EPSG:3338 in QGIS.\n%s'], msg);
    end
    shpFile = projectedFile;
end

S = shaperead(shpFile);
assert(~isempty(S) && isfield(S, 'LEVEL_2'), ...
    'Shapefile is empty or does not contain LEVEL_2.');
assert(all(strcmpi(string({S.Geometry}), 'Polygon')), ...
    'Filled map requires polygon geometries (not polylines).');

featureClass = strtrim(string({S.LEVEL_2}));
featureClass(ismissing(featureClass) | strlength(featureClass) == 0) = ...
    "Unclassified";
classes = unique(featureClass, 'stable');
nClasses = numel(classes);

% Deliberately distinct, subdued categorical colors (up to 9 classes).
% palette = {"#264653";"#287271";"#2a9d8f";"#8ab17d";"#e9c46a";"#efb366";"#f4a261";"#ee8959";"#e76f51"};%["#33a8c7";"#52e3e1";"#a0e426";"#fdf148";"#ffab00";"#f77976";"#f050ae";"#d883ff";"#9336fd"];%["#ffadad";"#ffd6a5";"#fdffb6";"#caffbf";"#9bf6ff";"#a0c4ff";"#bdb2ff";"#ffc6ff";"#ffd1ff"];
palette = [
    0.9059, 0.4353, 0.3176;
    0.8549, 0.5098, 0.2667;
    0.9373, 0.7020, 0.4000;
    0.9255, 0.8510, 0.6863;
    0.5412, 0.6941, 0.4902; 
    0.1647, 0.6157, 0.5608;
    0.1569, 0.4471, 0.4431;
    0.1490, 0.2745, 0.3255;
    0.3176, 0.2431, 0.2431 
    ]; 
if nClasses > size(palette, 1)
    palette = lines(nClasses);
end
faceColors = palette(1:nClasses,:);
edgeColors = palette(1:nClasses,:);

% 4. Figure and panel layout
fig = figure('Color', 'w', 'Position', [100, 100, 1700, 820]);

% Panel A: CIRCULAR GLOBE LOCATOR (orthographic perspective).
% Unlike geoaxes/Web Mercator, axesm('ortho') draws a circular hemisphere.
% Put Alaska in the upper-left/central part of the globe; leave a clear
% gap to panel B for an arrow to be added later in Illustrator.
globePosition = [0.020 0.19 0.240 0.66];
gax = axes('Parent', fig, 'Position', globePosition);
axes(gax);  % Make the preallocated axes current for axesm
axesm('ortho', ...
    'Origin', [50 -125 0], ...  % center latitude, longitude, rotation
    'Frame', 'on', ...
    'Grid', 'off', ...
    'FFaceColor', "#60b6fb", ...  % pale ocean
    'FEdgeColor', [1 1 1], 'FLineWidth', 1.1, ...
    'MeridianLabel', 'off', 'ParallelLabel', 'off', ...
    'MLineLocation', 30, 'PLineLocation', 30, ...
    'GColor', [.9 .9 .9], ...
    'GLineStyle', '--', 'GLineWidth', 0.45);
hold(gax, 'on');

% Offline, built-in global land polygons (NOT a tiled basemap).
land = shaperead('landareas.shp', 'UseGeoCoords', true);
geoshow(gax, land, 'FaceColor', "#ffffff", ...
    'EdgeColor', 'none', 'LineWidth', 0.25);
% geobasemap topographic
% Faint curved latitude/longitude lines, beneath Alaska highlight.
axes(gax);
hGrid = gridm('on');
set(hGrid(isgraphics(hGrid)), 'Clipping', 'on');

% Bright, filled Alaska rather than a rectangular extent marker.
% AK is the geographic polygon already loaded in section 2.
geoshow(gax, AK, 'FaceColor', [.92 .92 .92], ...
    'EdgeColor', 'k', 'LineWidth', .5);

% Maintain the globe's true circular outline (no stretched ellipse).
axis(gax, 'equal');
axis(gax, 'off');
% title(gax, '(a) Global context', 'FontSize', 13, ...
%     'FontWeight', 'bold');

% Panel B: ALASKA, in an equal-area projection with NO distracting basemap.
ax = axes('Parent', fig, 'Position', [0.305 0.11 1 1]);
hold(ax, 'on');
ax.Color = [0.97 0.98 0.99];  % pale ocean/background

% Fallback fill highlights Alaska land not covered by the input ecoregions.
plot(ax, alaskaPoly, 'FaceColor', [0.91 0.92 0.92], ...
    'EdgeColor', 'none', 'HandleVisibility', 'off');

hasPlotted = false(nClasses, 1);
nInvalid = 0;
for k = 1:numel(S)
    % Skip polygons whose bounding boxes do not touch the state extent.
    bbox = S(k).BoundingBox;
    if bbox(2,1) < xlimAK(1) || bbox(1,1) > xlimAK(2) || ...
       bbox(2,2) < ylimAK(1) || bbox(1,2) > ylimAK(2)
        continue
    end

    % Preserve multipart polygons and holes, then clip to Alaska.
    try
        regionPoly = polyshape(double(S(k).X), double(S(k).Y), ...
            'Simplify', true);
        if regionPoly.NumRegions == 0, continue; end
        clipped = intersect(regionPoly, alaskaPoly);
        if clipped.NumRegions == 0, continue; end
    catch
        nInvalid = nInvalid + 1;
        continue
    end

    classID = find(classes == featureClass(k), 1);
    plot(ax, clipped, ...
        'FaceColor', faceColors(classID,:), ...
        'EdgeColor', 'w', ...
        'LineWidth', 0.55, 'FaceAlpha', 1, ...
        'DisplayName', featureClass(k));
    hasPlotted(classID) = true;
end

assert(any(hasPlotted), ['No ecoregion polygons overlap Alaska. ' ...
    'Check shapefile CRS and state boundary.']);

% Strong state border on top. Small islands remain included.
plot(ax, alaskaPoly, 'FaceColor', 'none', ...
    'EdgeColor', 'w', 'LineWidth', 1.2, ...
    'HandleVisibility', 'off');

axis(ax, 'equal');
xlim(ax, xlimAK + [-xPad xPad]);
ylim(ax, ylimAK + [-yPad yPad]);
axis(ax, 'off');
% title(ax, '(b) Alaska Level-2 ecoregions', ...
    % 'FontSize', 14, 'FontWeight', 'bold');

lg = legend('show','Position',[0.814705882352939 0.457317079373491 0.140947062174479 0.248780481602118],...
    'Orientation','horizontal',...
    'Interpreter','latex',...
    'FontSize',12,...
    'Color',[1 1 1],'NumColumns',1);
lg.Title.String = 'Ecoregions (level-2)';

% Preserve carefully allocated axes positions after creating the legend.
gax.Position = globePosition;
ax.Position = [0.305 0.11 0.515 0.79];

% 5. Export
% exportgraphics(fig, outFile, 'Resolution', 300);
% Vector PDF keeps boundaries/text editable for adding an arrow in Illustrator.
% exportgraphics(fig, outPdf, 'ContentType', 'image', 'Resolution',300);
% fprintf('Exported PNG: %s\n', outFile);
fprintf('Exported PDF: %s\n', outPdf);
fprintf('Ecoregion classes plotted: %d of %d\n', ...
    nnz(hasPlotted), nClasses);
if nInvalid > 0
    warning('%d polygons could not be processed. Inspect geometry.', nInvalid);
end


