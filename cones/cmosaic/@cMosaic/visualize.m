function visualizationParams = visualize(obj, varargin)
% Visualize different aspects of a @cMosaic or its activation
%
% TODO:
%   Comments, extraction of useful utilities for reuse.
%
% Syntax:
%   cm = cMosaic(); cm.visualize();
%
% Brief description
%   These are the Cottaris visualization functions.
%
% Input
%   obj - a cMosaic
%
% Optional key/val
%   Many.  Not yet documented here.  Sigh.
%
% Output
%   visualizationParams - Using these as the varargin should produce
%       the same plot.
%
% Description
%   The number of parameters is large and the possibilities are vast.
%   To simplify, we also provide the user with a set of simpler calls
%   in cMosaic.plot.  Those routine interface to this one regularly.
%
%   It is likely that a function cMosaicPlot() will be implemented
%   someday.
%
%   Also, we are considering making this routine visualize(cm,...) and
%   having it live outside of the class.  We can leave just the
%   cm.plot as part of the class.  Noodling, not sure what I think (BW).
%
%   You can see the many settable visualize params
%
%        visParams = cm.visualize('params')
%
%   Also, display the various settable params and info about them
%
%        cm.visualize('help');
%
%  The source code contains examples.
%
%  See also
%   cMosaic.plot (an interface to this)
%   There are tutorials in tutorials/cones/cMosaic

% Examples:
%{
cm = cMosaic;

% Visualize the cone mosaic
cm.visualize();        

% Retrieve the visualization parameters
pStruct = cm.visualize('params') 

cm.visualize('density contour overlay',true,...
             'crosshairs on fovea',true, ...
             'label retinal meridians',true);   
%}

%% History
%  12/19/23  dhb  Add 'verbose' flag.  Remove red from text that isn't
%                 actually an error.  In general, any text printed by a
%                 function would ideally be controllable all the way down
%                 a calling chain, and won't be red unless it represents
%                 something bad.  Here, I don't think visualizing a
%                 circular aperture as a circle rises to red.

%% If the call is
%
%   cm.visualize('params') or cm.visualize('help')
%
% we provide some help.
%
if ~isempty(varargin) && (isequal(varargin{1},'params') || isequal(varargin{1},'help'))
    visualizationParams = visualizeParams(varargin{1});
    return;
else
    visualizationParams = '';
end

%% If key/val pairs, force to lower case, no spaces.
%
% I (BW) spent a lot of time arranging this, but it is always possible I
% missed something.
if numel(varargin) > 1
    varargin = ieParamFormat(varargin);
end

p = inputParser;
p.addParameter('domain', 'degrees', @(x)(ischar(x) && (ismember(x, {'degrees', 'microns'}))));
p.addParameter('domainvisualizationlimits', [], @(x)((isempty(x))||(numel(x)==4)));
p.addParameter('domainvisualizationticks', [], @(x)(isempty(x)||(isstruct(x)&&((isfield(x, 'x'))&&(isfield(x,'y'))))));

% Worried about these parameters upper/lower space issues
p.addParameter('visualizedconeaperture', 'geometricarea', @(x)ismember(ieParamFormat(x), ...
    {'lightcollectingarea', 'geometricarea', 'conespacing', ...
    'lightcollectingareacharacteristicdiameter', 'lightcollectingarea2sigma', ...
    'lightcollectingarea4sigma', 'lightcollectingarea5sigma', 'lightcollectingarea6sigma'}));

% Specifies how finely to sample the circle representing the cone
% aperture.  Default values are assigned below that depend on the
% number of cones in the mosaic.  When there are few, the default is
% 72 and when there are many the default is 6.
p.addParameter('visualizedconeaperturethetasamples', [], @(x)(isempty(x) || isscalar(x)));

% Cone rendering parameters
p.addParameter('visualizecones', true, @islogical);
p.addParameter('labelcones', true, @islogical);
p.addParameter('labelconesinactivationmap', false, @islogical);
p.addParameter('conesalpha', 1.0, @isscalar);
p.addParameter('conesedgealpha', 1.0, @isscalar);
p.addParameter('coneslinewidth', [], @(x)(isempty(x)||isscalar(x)))
p.addParameter('labelconeswithindices', [], @(x)(isempty(x)||isnumeric(x)));
p.addParameter('outlinedconeswithindices', [], @(x)(isempty(x)||isnumeric(x)));
p.addParameter('densitycontouroverlay', false, @islogical);
p.addParameter('densitycontourlevels', [], @isnumeric);
p.addParameter('densitycontourlevellabelsdisplay', false, @islogical);
p.addParameter('densitycolormap', [], @(x)(isempty(x)||(size(x,2) == 3)));

p.addParameter('withsuperimposedopticalimage', [], @(x)(isempty(x) || isstruct(x)));
p.addParameter('withsuperimposedopticalimagealpha', 0.7, @isnumeric);
p.addParameter('withsuperimposedrgbopticalimage', [], @isnumeric);
p.addParameter('withsuperimposedrgbopticalimagealpha', 0.7, @isnumeric);
p.addParameter('withsuperimposedrgbopticalimagespatialsupportmicrons', [], @isnumeric);

p.addParameter('withsuperimposedpsf', [], @(x)(isempty(x) || isstruct(x)));
p.addParameter('withsuperimposedpsfcontourlinewidth', 1.0, @isscalar);
p.addParameter('withsuperimposedpsfcontourlinecolor', [], @(x)(isempty(x)||((isvector(x))&&(numel(x) == 3))));
p.addParameter('withsuperimposedpsfcolormap', [], @(x)(isempty(x)||(size(x,2) == 3)));

p.addParameter('activation', []);
p.addParameter('activationrange', [],@(x)((isempty(x))||(numel(x)==2)));
p.addParameter('activationcolormap', [], @(x)(isempty(x)||(size(x,2) == 3)));
p.addParameter('verticaldensitycolorbar', false, @islogical);
p.addParameter('horizontalactivationcolorbar', false, @islogical);
p.addParameter('verticalactivationcolorbar', false, @islogical);
p.addParameter('horizontalactivationcolorbarinside', false, @islogical);
p.addParameter('verticalactivationcolorbarinside', false, @islogical);
p.addParameter('colorbarticklabelpostfix', '', @ischar);
p.addParameter('colorbarticklabelcolor',  [], @(x)(isempty(x)||((isvector(x))&&(numel(x) == 3))));

p.addParameter('horizontalactivationsliceeccentricity', [], @(x)((isempty(x))||(isscalar(x))));
p.addParameter('verticalactivationsliceeccentricity', [], @(x)((isempty(x))||(isscalar(x))));

p.addParameter('crosshairsonmosaiccenter', false, @islogical);
p.addParameter('crosshairsatposition', [], @(x)((isempty(x))||(numel(x)==2)));
p.addParameter('crosshairsonfovea', false, @islogical);
p.addParameter('crosshairsonopticalimagecenter', false, @islogical);
p.addParameter('crosshairscolor', [], @(x)(isempty(x)||((isvector(x))&&(numel(x) == 3))));

p.addParameter('displayedeyemovementdata', [], @(x)(isempty(x)||(isstruct(x))));
p.addParameter('currentemposition', [], @(x)(isempty(x)||(numel(x)==2)));

p.addParameter('labelretinalmeridians', false, @islogical);
p.addParameter('noxlabel', false, @islogical);
p.addParameter('noylabel', false, @islogical);

p.addParameter('figurehandle', [], @(x)(isempty(x)||isa(x, 'handle')));
p.addParameter('axeshandle', [], @(x)(isempty(x)||isa(x, 'handle')));
p.addParameter('clearaxesbeforedrawing', true, @islogical);


p.addParameter('fontsize', 16, @isscalar);
p.addParameter('fontangle', 'normal', @(x)(ismember(lower(x), {'normal', 'italic'})));
p.addParameter('colorbarfontsize', 16, @(x)(isempty(x)||(isscalar(x))));
p.addParameter('backgroundcolor', [], @(x)( (ischar(x)&&((strcmp(x,'none'))||(strcmp(x,'mean of color map'))) ) || isempty(x) || ((isvector(x))&&(numel(x) == 3))));
p.addParameter('figurebackgroundcolor', [1 1 1], @(x)( (ischar(x)&&((strcmp(x,'none'))||(strcmp(x,'mean of color map'))) ) || isempty(x) || ((isvector(x))&&(numel(x) == 3))));
p.addParameter('plottitle', '', @(x)(isempty(x) || ischar(x) || islogical(x) || iscell(x)));
p.addParameter('plottitlecolor', [0 0 0], @isnumeric);
p.addParameter('plottitlefontsize', 16, @isscalar);
p.addParameter('plottitlefontweight', 'normal', @ischar);
p.addParameter('textdisplay', '',@(x)(isempty(x) || ischar(x)));
p.addParameter('textdisplaycolor', [], @isnumeric);

p.addParameter('withfigureformat', [], @isstruct);
p.addParameter('verbose',true,@islogical);

p.parse(varargin{:});
figureFormat = p.Results.withfigureformat;
domain = p.Results.domain;
domainVisualizationLimits = p.Results.domainvisualizationlimits;
domainVisualizationTicks  = p.Results.domainvisualizationticks;
visualizedConeAperture = p.Results.visualizedconeaperture;
visualizedConeApertureThetaSamples = p.Results.visualizedconeaperturethetasamples;
figureHandle = p.Results.figurehandle;
axesHandle = p.Results.axeshandle;
fontangle = p.Results.fontangle;
verticalDensityColorBar = p.Results.verticaldensitycolorbar;
densityContourOverlay = p.Results.densitycontouroverlay;
densityContourLevels = p.Results.densitycontourlevels;
densityContourLevelLabelsDisplay = p.Results.densitycontourlevellabelsdisplay;
densityColorMap = p.Results.densitycolormap;
superimposedOpticalImage = p.Results.withsuperimposedopticalimage;
superimposedOpticalImageAlpha = p.Results.withsuperimposedopticalimagealpha;
superimposedRGBopticalImageSpatialSupportMicrons = p.Results.withsuperimposedrgbopticalimagespatialsupportmicrons;
superimposedRGBopticalImage = p.Results.withsuperimposedrgbopticalimage;
superimposedRGBopticalImageAlpha = p.Results.withsuperimposedrgbopticalimagealpha;
superimposedPSF = p.Results.withsuperimposedpsf;
superimposedPSFcontourLineWidth = p.Results.withsuperimposedpsfcontourlinewidth;
superimposedPSFcontourLineColor = p.Results.withsuperimposedpsfcontourlinecolor;
superimposedPSFcolorMap = p.Results.withsuperimposedpsfcolormap;
activation = p.Results.activation;
activationRange = p.Results.activationrange;
currentEMposition = p.Results.currentemposition;
crossHairsOnMosaicCenter = p.Results.crosshairsonmosaiccenter;
crossHairsOnOpticalImageCenter = p.Results.crosshairsonopticalimagecenter;
crossHairsAtPosition = p.Results.crosshairsatposition;
visualizeCones = p.Results.visualizecones;
labelCones = p.Results.labelcones;
labelConesInActivationMap = p.Results.labelconesinactivationmap;
faceAlphaCones = p.Results.conesalpha;
edgeAlphaCones = p.Results.conesedgealpha;
lineWidthCones = p.Results.coneslinewidth;
labelConesWithIndices = p.Results.labelconeswithindices;
outlinedConesWithIndices = p.Results.outlinedconeswithindices;
labelRetinalMeridians = p.Results.labelretinalmeridians;
crossHairsOnFovea = p.Results.crosshairsonfovea;
crossHairsColor = p.Results.crosshairscolor;
noXlabel = p.Results.noxlabel;
noYlabel = p.Results.noylabel;
displayedEyeMovementData = p.Results.displayedeyemovementdata;

fontSize  = p.Results.fontsize;
colorbarFontSize  = p.Results.colorbarfontsize;
cMap = p.Results.activationcolormap;

verticalColorBar  = p.Results.verticalactivationcolorbar;
colorbarTickLabelColor = p.Results.colorbarticklabelcolor;
horizontalColorBar = p.Results.horizontalactivationcolorbar;
verticalColorBarInside = p.Results.verticalactivationcolorbarinside;
horizontalColorBarInside = p.Results.horizontalactivationcolorbarinside;
colorBarTickLabelPostFix = p.Results.colorbarticklabelpostfix;

horizontalActivationSliceEccentricity = p.Results.horizontalactivationsliceeccentricity;
verticalActivationSliceEccentricity = p.Results.verticalactivationsliceeccentricity;
backgroundColor = p.Results.backgroundcolor;
figureBackgroundColor = p.Results.figurebackgroundcolor;

plotTitle  = p.Results.plottitle;
plotTitleColor = p.Results.plottitlecolor;
plotTitleFontSize = p.Results.plottitlefontsize;
plotTitleFontWeight = p.Results.plottitlefontweight;

textDisplay    = p.Results.textdisplay;
textDisplayColor = p.Results.textdisplaycolor;
clearAxesBeforeDrawing = p.Results.clearaxesbeforedrawing;



if (~isempty(activation))
    labelCones = false;
    if (labelConesInActivationMap)
        % Colored cones in addition to activiation level.
        labelCones = true;
    end
end

if (isempty(backgroundColor))
    backgroundColor = [0.7 0.7 0.7];
end

if (isempty(colorbarTickLabelColor))
    colorbarTickLabelColor = [1 0.5 0];
end

if (~isempty(labelConesWithIndices))
    labelCones = false;
end

%% Determine what eye movement data have to be displayed
if (isstruct(displayedEyeMovementData))
    if (ischar(displayedEyeMovementData.trial))
        switch(displayedEyeMovementData.trial)
            case 'all'
                displayedTrials = 1:size(obj.fixEMobj.emPosArcMin,1);
            otherwise
                error('unknown ''displayedEyeMovementData.trial'': ''%s''.', displayedEyeMovementData.trial);
        end
    else
        displayedTrials = displayedEyeMovementData.trial;
    end
    if (ischar(displayedEyeMovementData.timePoints))
        switch(displayedEyeMovementData.timePoints)
            case 'all'
                displayedTimePoints = 1:size(obj.fixEMobj.emPosArcMin,2);
            otherwise
                error('unknown ''displayedEyeMovementData.timePoints'': ''%s''.', displayedEyeMovementData.timePoints);
        end
    else
        displayedTimePoints = displayedEyeMovementData.timePoints;
    end
end

%% Determine displayed domain (degs or microns)
switch (domain)
    case 'degrees'
        rfPositions = obj.coneRFpositionsDegs;
        rfSpacings = obj.coneRFspacingsDegs;
        rfApertureDiameters = obj.coneApertureDiametersDegs;
        rfDiameters = rfApertureDiameters/obj.coneApertureToDiameterRatio;

        rfProximityThreshold = 1/270;
        if (isstruct(displayedEyeMovementData))
            emPath = -1/60*obj.fixEMobj.emPosArcMin(displayedTrials,displayedTimePoints,:);
        else
            emPath = [];
        end
    case 'microns'
        rfPositions = obj.coneRFpositionsMicrons;
        rfSpacings = obj.coneRFspacingsMicrons;
        rfApertureDiameters = obj.coneApertureDiametersMicrons;
        rfDiameters = rfApertureDiameters/obj.coneApertureToDiameterRatio;

        rfProximityThreshold = 1;
        if (isstruct(displayedEyeMovementData))
            emPath = -obj.fixEMobj.emPosMicrons(displayedTrials,displayedTimePoints,:);
        else
            emPath = [];
        end
end


%% Show the emPath on the center of the mosaic
emPath = bsxfun(@plus, emPath, reshape(mean(rfPositions,1), [1 1 2]));

%% Determine X,Y limits
if (isempty(domainVisualizationLimits))
    xRange(1) = min(rfPositions(:,1));
    xRange(2) = max(rfPositions(:,1));
    if (xRange(2) == xRange(1))
        switch (domain)
            case 'degrees'
                xRange = xRange(1) + 0.02*[-1 1];
            case 'microns'
                xRange = xRange(1) + 2*[-1 1];
        end
    end
    yRange(1) = min(rfPositions(:,2));
    yRange(2) = max(rfPositions(:,2));
    if (yRange(2) == yRange(1))
        switch (domain)
            case 'degrees'
                yRange = yRange(1) + 0.02*[-1 1];
            case 'microns'
                yRange = yRange(1) + 2*[-1 1];
        end
    end
    xx = xRange(2)-xRange(1);
    yy = yRange(2)-yRange(1);
    xRange(1) = xRange(1)-xx*0.02;
    xRange(2) = xRange(2)+xx*0.02;
    yRange(1) = yRange(1)-yy*0.02;
    yRange(2) = yRange(2)+yy*0.02;
else
    xRange(1) = domainVisualizationLimits(1);
    xRange(2) = domainVisualizationLimits(2);
    yRange(1) = domainVisualizationLimits(3);
    yRange(2) = domainVisualizationLimits(4);
end


%% Set figure size
if (isempty(figureHandle)) && (isempty(axesHandle))
    figureHandle = ieFigure(); clf;
    prevUnits = get(figureHandle, 'Units');
    if isempty(prevUnits)
        prevUnits = 'pixels';
    end
    restoreUnits = onCleanup(@() set(figureHandle, 'Units', prevUnits));
    set(figureHandle, 'Units', 'pixels');
    set(figureHandle, 'Position', [10 10 700 700], 'Color', [1 1 1]);
    axesHandle = subplot('Position', [0.11 0.07 0.85 0.90]);
elseif (isempty(figureHandle)) && (~isempty(axesHandle))
    % do nothing, we will draw the the passed axesHandle
else
    if (isempty(axesHandle))
        figure(figureHandle);
        clf;
        % A supplied figure may use normalized units. Position is specified
        % in pixels, so switch units explicitly and then restore them.
        originalFigureUnits = figureHandle.Units;
        figureHandle.Units = 'pixels';
        set(figureHandle, 'Position', [10 10 700 700], 'Color', [1 1 1]);
        figureHandle.Units = originalFigureUnits;
        axesHandle = subplot('Position', [0.09 0.07 0.85 0.90]);
    end

    if (clearAxesBeforeDrawing)
        cla(axesHandle);
    end
end
visualizationParams.figureHandle = figureHandle;  % Return these.
visualizationParams.axesHandle   = axesHandle;

% Number of cones
conesNum = numel(rfSpacings);

% Aperture shape will be a circle.  We sample more finely when there
% are fewer cones.  NC used as many as 72 samples.  BW
if (isempty(visualizedConeApertureThetaSamples))
    if (conesNum < 40000),       deltaAngle = 30;  % 12 samples
    elseif (conesNum < 60000),   deltaAngle = 45;  %  8 samples
    else,                        deltaAngle = 60;  %  6 samples
    end
else
    % User specified
    deltaAngle = 360/visualizedConeApertureThetaSamples;
end

% Generate cone aperture shape as a set of (x,y) values.  The
% deltaAngle determines the sampling rate around the circle.
iTheta = (0:deltaAngle:360) / 180 * pi;
coneApertureShape.x = cos(iTheta);
coneApertureShape.y = sin(iTheta);

if (clearAxesBeforeDrawing)
    cla(axesHandle);
end
hold(axesHandle, 'on');

%% Visualize cone apertures
switch (ieParamFormat(visualizedConeAperture))
    case ieParamFormat('coneSpacing')
        visualizedApertures = rfSpacings;

    case ieParamFormat('geometricArea')
        visualizedApertures = rfDiameters;

    case ieParamFormat('lightCollectingArea')
        visualizedApertures = rfApertureDiameters;

    case ieParamFormat('lightCollectingAreaCharacteristicDiameter')
        if (isfield(obj.coneApertureModifiers, 'shape') && (strcmp(obj.coneApertureModifiers.shape, 'Gaussian')))
            gaussianSigma = obj.coneApertureModifiers.sigma;
            visualizedApertures = 2*sqrt(2)*gaussianSigma*rfApertureDiameters;
        else
            if (p.Results.verbose)
                fprintf('Cone aperture is not Gaussian, so cannot visualize characteristic radius. Visualizing the diameter\n');
            end
            visualizedApertures = rfApertureDiameters;
        end

    case ieParamFormat('lightCollectingArea2sigma')
        if (isfield(obj.coneApertureModifiers, 'shape') && (strcmp(obj.coneApertureModifiers.shape, 'Gaussian')))
            gaussianSigma = obj.coneApertureModifiers.sigma;
            visualizedApertures = 2*gaussianSigma*rfApertureDiameters;
        else
            if (p.Results.verbose)
                fprintf('Cone aperture is not Gaussian, so cannot visualize 2xsigma. Visualizing the diameter\n');
            end
            visualizedApertures = rfApertureDiameters;
        end

    case ieParamFormat('lightCollectingArea4sigma')
        if (isfield(obj.coneApertureModifiers, 'shape') && (strcmp(obj.coneApertureModifiers.shape, 'Gaussian')))
            gaussianSigma = obj.coneApertureModifiers.sigma;
            visualizedApertures = 4*gaussianSigma*rfApertureDiameters;
        else
            if (p.Results.verbose)
                fprintf('Cone aperture is not Gaussian, so cannot visualize 4xsigma. Visualizing the diameter\n');
            end
            visualizedApertures = rfApertureDiameters;
        end

    case ieParamFormat('lightCollectingArea5sigma')
        if (isfield(obj.coneApertureModifiers, 'shape') && (strcmp(obj.coneApertureModifiers.shape, 'Gaussian')))
            gaussianSigma = obj.coneApertureModifiers.sigma;
            visualizedApertures = 5*gaussianSigma*rfApertureDiameters;
        else
            if (p.Results.verbose)
                fprintf('Cone aperture is not Gaussian, so cannot visualize 5xsigma. Visualizing the diameter\n');
            end
            visualizedApertures = rfApertureDiameters;
        end

    case ieParamFormat('lightCollectingArea6sigma')
        if (isfield(obj.coneApertureModifiers, 'shape') && (strcmp(obj.coneApertureModifiers.shape, 'Gaussian')))
            gaussianSigma = obj.coneApertureModifiers.sigma;
            visualizedApertures = 6*gaussianSigma*rfApertureDiameters;
        else
            visualizedApertures = rfApertureDiameters;
            if (p.Results.verbose)
                fprintf('Cone aperture is not Gaussian, so cannot visualize 6xsigma. Visualizing the diameter\n');
            end
        end

    otherwise
        error('Unknown visualizedConeAperture (%s)', visualizedConeAperture);
end


if (~isempty(activation))
    if (isempty(activationRange))
        activationRange(1) = min(activation(:));
        activationRange(2) = max(activation(:));
    end
    if (activationRange(1) == activationRange(2))
        activationRange(1) = activationRange(1)-0.1;
        activationRange(2) = activationRange(2)+0.1;
    end


    activation = (activation - activationRange(1))/(activationRange(2)-activationRange(1));
    activation(activation<0) = 0;
    activation(activation>1) = 1;

    % Visualize activations
    faceAlpha = 1.0;
    edgeAlpha = 1.0;
    % Plot L-cone activations
    renderPatchArray(axesHandle, coneApertureShape, visualizedApertures(obj.lConeIndices)*0.5, ...
        rfPositions(obj.lConeIndices,:), activation(obj.lConeIndices), [0 0 0], 0.1, faceAlpha, edgeAlpha);
    % Plot M-cone activations
    renderPatchArray(axesHandle, coneApertureShape, visualizedApertures(obj.mConeIndices)*0.5, ...
        rfPositions(obj.mConeIndices,:), activation(obj.mConeIndices), [0 0 0], 0.1, faceAlpha, edgeAlpha);
    % Plot S-cone activations
    renderPatchArray(axesHandle, coneApertureShape, visualizedApertures(obj.sConeIndices)*0.5, ...
        rfPositions(obj.sConeIndices,:), activation(obj.sConeIndices), [0 0 0], 0.1, faceAlpha, edgeAlpha);
    % Plot K-cone activations
    renderPatchArray(axesHandle, coneApertureShape, visualizedApertures(obj.kConeIndices)*0.5, ...
        rfPositions(obj.kConeIndices,:), activation(obj.kConeIndices), [0 0 0], 0.1, faceAlpha, edgeAlpha);

    if (~isempty(verticalActivationSliceEccentricity))
        d = abs(rfPositions(:,2)-verticalActivationSliceEccentricity);
        idx = find(d < rfProximityThreshold);
        activationSlice = squeeze(activation(idx));
        h = stem(rfPositions(idx,1), rfPositions(idx,2) + activationSlice*0.2*(yRange(2)-yRange(1)), ...
            'filled',  'g-', 'LineWidth', 1.5);
        h.BaseValue = verticalActivationSliceEccentricity;
    end
end

if (visualizeCones)
    % Visualize cone types

    lineWidth = 1.0;
    % Plot L-cones
    if (labelCones) || (~isempty(labelConesWithIndices))
        edgeColor = [0.1 0.1 0.1];
    else
        edgeColor = [0.5 0.5 0.5];
    end

    if (~isempty(activation))
        faceAlphaCones = 0.0;
        edgeColor = obj.lConeColor;
        lineWidth = 0.5;
    end

    if (~isempty(lineWidthCones))
        lineWidth = lineWidthCones;
    end
    
    if (labelCones)
        renderPatchArray(axesHandle, coneApertureShape, visualizedApertures(obj.lConeIndices)*0.5, ...
            rfPositions(obj.lConeIndices,:), 1/4*0.9, edgeColor, lineWidth, faceAlphaCones, edgeAlphaCones);
    elseif (~isempty(labelConesWithIndices))
        includedLconeIndices = intersect(obj.lConeIndices, labelConesWithIndices);
        excludedLconeIndices = setdiff(obj.lConeIndices, includedLconeIndices);
        renderPatchArray(axesHandle, coneApertureShape, visualizedApertures(includedLconeIndices)*0.5, ...
            rfPositions(includedLconeIndices,:), 1/5*0.9, [1 0 0], lineWidth, faceAlphaCones, edgeAlphaCones);
        renderPatchArray(axesHandle, coneApertureShape, visualizedApertures(excludedLconeIndices)*0.5, ...
            rfPositions(excludedLconeIndices,:), 5/4*0.9, [0 0 0], lineWidth, faceAlphaCones, edgeAlphaCones);
    end

    % Plot M-cones
    if (labelCones) || (~isempty(labelConesWithIndices))
        edgeColor = [0.1 0.1 0.1];
    else
        edgeColor = [0.5 0.5 0.5];
    end

    if (~isempty(activation))
        faceAlphaCones = 0.0;
        edgeColor = obj.mConeColor;
        lineWidth = 0.5;
    end

    if (~isempty(lineWidthCones))
        lineWidth = lineWidthCones;
    end

    if (labelCones)
        renderPatchArray(axesHandle, coneApertureShape, visualizedApertures(obj.mConeIndices)*0.5, ...
            rfPositions(obj.mConeIndices,:), 2/4*0.9, edgeColor, lineWidth, faceAlphaCones, edgeAlphaCones);
    elseif (~isempty(labelConesWithIndices))
        includedMconeIndices = intersect(obj.mConeIndices, labelConesWithIndices);
        excludedMconeIndices = setdiff(obj.mConeIndices, includedMconeIndices);
        renderPatchArray(axesHandle, coneApertureShape, visualizedApertures(includedMconeIndices)*0.5, ...
            rfPositions(includedMconeIndices,:), 2/5*0.9, [0 1 0], lineWidth, faceAlphaCones, edgeAlphaCones);
        renderPatchArray(axesHandle, coneApertureShape, visualizedApertures(excludedMconeIndices)*0.5, ...
            rfPositions(excludedMconeIndices,:), 5/4*0.9, [0 0 0], lineWidth, faceAlphaCones, edgeAlphaCones);
    end


    % Plot S-cones
    if (labelCones)  || (~isempty(labelConesWithIndices))
        edgeColor = [0.1 0.1 0.1];
    else
        edgeColor = [0.5 0.5 0.5];
    end

    if (~isempty(activation))
        faceAlphaCones = 0.0;
        edgeColor = obj.sConeColor;
        lineWidth = 0.5;
    end

    if (~isempty(lineWidthCones))
        lineWidth = lineWidthCones;
    end

    if (labelCones)
        renderPatchArray(axesHandle, coneApertureShape, visualizedApertures(obj.sConeIndices)*0.5, ...
            rfPositions(obj.sConeIndices,:), 3/4*0.9, edgeColor, lineWidth, faceAlphaCones, edgeAlphaCones);
    elseif (~isempty(labelConesWithIndices))
        includedSconeIndices = intersect(obj.sConeIndices, labelConesWithIndices);
        excludedSconeIndices = setdiff(obj.sConeIndices, includedSconeIndices);

        renderPatchArray(axesHandle, coneApertureShape, visualizedApertures(includedSconeIndices)*0.5, ...
            rfPositions(includedSconeIndices,:), 3/5*0.9, [0 0 1], lineWidth, faceAlphaCones, edgeAlphaCones);
        renderPatchArray(axesHandle, coneApertureShape, visualizedApertures(excludedSconeIndices)*0.5, ...
            rfPositions(excludedSconeIndices,:), 5/4*0.9, [0 0 0], lineWidth, faceAlphaCones, edgeAlphaCones);
    end


    % Plot K-cones
    if (labelCones)  || (~isempty(labelConesWithIndices))
        edgeColor = [1 1 0];
    else
        edgeColor = [0.5 0.5 0.5];
    end
    if (labelCones)
        renderPatchArray(axesHandle, coneApertureShape, visualizedApertures(obj.kConeIndices)*0.5, ...
            rfPositions(obj.kConeIndices,:), 4/4*0.9, [0 0 0], lineWidth, faceAlphaCones, edgeAlphaCones);
    elseif (~isempty(labelConesWithIndices))
        includedKconeIndices = intersect(obj.kConeIndices, labelConesWithIndices);
        excludedKconeIndices = setdiff(obj.kConeIndices, includedKconeIndices);
        renderPatchArray(axesHandle, coneApertureShape, visualizedApertures(includedKconeIndices)*0.5, ...
            rfPositions(includedKconeIndices,:), 4/5*0.9, edgeColor, lineWidth, faceAlphaCones, edgeAlphaCones);
        renderPatchArray(axesHandle, coneApertureShape, visualizedApertures(excludedKconeIndices)*0.5, ...
            rfPositions(excludedKconeIndices,:), 5/4*0.9, [0 0 0], lineWidth, faceAlphaCones, edgeAlphaCones);
    end

    if (~isempty(outlinedConesWithIndices))
        for iOutlinedCone = 1:numel(outlinedConesWithIndices)
            theOutlinedConePos = rfPositions(outlinedConesWithIndices(iOutlinedCone),:);
            theOutlinedConeRectWidth = rfDiameters(outlinedConesWithIndices(iOutlinedCone));
            xx = theOutlinedConePos(1) + 0.5*theOutlinedConeRectWidth*[-1  1 1 -1 -1];
            yy = theOutlinedConePos(2) + 0.5*theOutlinedConeRectWidth*[-1 -1 1  1 -1];
            plot(axesHandle, xx, yy, 'k-', 'LineWidth', 2.0);
            plot(axesHandle, xx, yy, 'y--', 'LineWidth', 1.0);
        end
    end
end % visualizeCones

if (densityContourOverlay)
    % Compute dense 2D map
    sampledPositions{1} = linspace(xRange(1), xRange(2), 24);
    sampledPositions{2} = linspace(yRange(1), yRange(2), 24);

    % Convert spacing to density
    if (strcmp(domain, 'microns'))
        % Convert to mm, so we report density in cones / mm^2
        density2DMap = cMosaic.densityMap(rfPositions, rfSpacings/1e3, sampledPositions);
    else
        density2DMap = cMosaic.densityMap(rfPositions, rfSpacings, sampledPositions);
    end

    [densityContourX,densityContourY] = meshgrid(sampledPositions{1}, sampledPositions{2});

    % Render contour map
    if (isempty(densityContourLevels))
        densityContourLevels = round(prctile(density2DMap(:), [1 5 15 30 50 70 85 95 99])/100)*100;
    end
    contourLabelSpacing = 4000;
    if (isempty(densityColorMap))
        [cH, hH] = contour(axesHandle, densityContourX, densityContourY, ...
            density2DMap, densityContourLevels, 'LineColor', 'k', 'LineWidth', 2.0, ...
            'ShowText', densityContourLevelLabelsDisplay, 'LabelSpacing', contourLabelSpacing);
        clabel(cH,hH,'FontWeight','bold', 'FontSize', 16, ...
            'Color', [0 0 0], 'BackgroundColor', 'none');
    else
        [cH, hH] = contourf(axesHandle, densityContourX, densityContourY, ...
            density2DMap, densityContourLevels, 'LineColor', 'k', 'LineWidth', 2.0, ...
            'ShowText', densityContourLevelLabelsDisplay, 'LabelSpacing', contourLabelSpacing);
        clabel(cH,hH,'FontWeight','bold', 'FontSize', 16, ...
            'Color', [1 1 1], 'BackgroundColor', 'none');
    end
end


% Add crosshairs
if (~isempty(crossHairsAtPosition))
    crossHairsColor = [0 0 0];
    % Crosshairs centered on the middle of the mosaic
    xx1 = [xRange(1) xRange(2)];
    yy1 = crossHairsAtPosition(2)*[1 1];
    xx2 = crossHairsAtPosition(1)*[1 1];
    yy2 = [yRange(1) yRange(2)];
    plot(axesHandle, xx1, yy1, '-', 'Color', crossHairsColor, 'LineWidth', 1.5);
    plot(axesHandle, xx2, yy2,  '-', 'Color', crossHairsColor,'LineWidth', 1.5);
end

if (crossHairsOnMosaicCenter) || (crossHairsOnOpticalImageCenter) || (crossHairsOnFovea)

    if (isempty(crossHairsColor))
        if (isempty(activation))
            if (strcmp(backgroundColor, 'none'))
                crossHairsColor = [0 0 0];
            else
                crossHairsColor = 1-backgroundColor;
            end
        else
            crossHairsColor = [1 0 0];
        end
    end

    if (crossHairsOnMosaicCenter)
        % Crosshairs centered on the middle of the mosaic
        xx1 = [xRange(1) xRange(2)];
        yy1 = mean(yRange)*[1 1];
        xx2 = mean(xRange)*[1 1];
        yy2 = [yRange(1) yRange(2)];
    elseif (crossHairsOnFovea)
        % Crosshairs centered on [0 0]
        switch (domain)
            case 'degrees'
                xx1 = 30*[-1 1];
                yy2 = 30*[-1 1];
            case 'microns'
                xx1 = 30*[-1 1]*300;
                yy2 = 30*[-1 1]*300;
        end
        yy1 = [0 0];
        xx2 = [0 0];
    else
        % Crosshairs centered on the middle of the optical image, i.e.,
        % (0,0) or current em position, if that is passed in
        xx1 = [xRange(1) xRange(2)];
        if (~isempty(currentEMposition))
            yy1 = -[1 1] * currentEMposition(2);
            xx2 = -[1 1] * currentEMposition(1);
        else
            yy1 = [0 0];
            xx2 = [0 0];
        end
        yy2 = [yRange(1) yRange(2)];
    end
    plot(axesHandle, xx1, yy1, '-', 'Color', crossHairsColor, 'LineWidth', 1.5);
    plot(axesHandle, xx2, yy2,  '-', 'Color', crossHairsColor,'LineWidth', 1.5);
end


% Superimpose eye movement path(s)
if (~isempty(emPath))
    assert(size(emPath,3) == 2, sprintf('The third dimension of an emPath must be 2.'));
    nTrials = size(emPath,1);
    if (nTrials > 1)
        lineColors = brewermap(nTrials, 'Spectral');
    else
        lineColors = [1 0 0];
    end
    for emTrialIndex = 1:nTrials
        plot(axesHandle, emPath(emTrialIndex,:,1), emPath(emTrialIndex,:,2), ...
            'k-', 'LineWidth', 4.0);
    end
    for emTrialIndex = 1:nTrials
        plot(axesHandle, emPath(emTrialIndex,:,1), emPath(emTrialIndex,:,2), ...
            '-', 'LineWidth', 2, 'Color', squeeze(lineColors(emTrialIndex,:)));
    end
end

% Superimpose an optical image
if (~isempty(superimposedOpticalImage))
    superimposeTheOpticalImage(obj, axesHandle, domain, ...
        superimposedOpticalImage, superimposedOpticalImageAlpha);
end

% Superimpose an RGB optical image
if (~isempty(superimposedRGBopticalImage))
    assert(ndims(superimposedRGBopticalImage) == 3, ...
        'The superimposed RGB optical image must be an N x N x 3 matrix');

    assert(size(superimposedRGBopticalImage,3) == 3, ...
        'The superimposed RGB optical image must be an N x N x 3 matrix');

    assert(size(superimposedRGBopticalImage,1) == size(superimposedRGBopticalImage,2), ...
        'The superimposed RGB optical image must be an N x N x 3 matrix');

    assert(~isempty(superimposedRGBopticalImageSpatialSupportMicrons), ...
        'You must pass a spatial support (in microns) for the passed superimposed RGB optical image');

    assert(numel(superimposedRGBopticalImageSpatialSupportMicrons) == size(superimposedRGBopticalImage,1), ...
        'The **spatial support** of superimposed RGB optical image does not match the size of the passed superimposed RGC optical image');

    assert(numel(superimposedRGBopticalImageSpatialSupportMicrons) == size(superimposedRGBopticalImage,2), ...
        'The **spatial support** of superimposed RGB optical image does not match the size of the passed superimposed RGC optical image');

    superimposeRGBopticalImage(obj, axesHandle, domain, ...
        superimposedRGBopticalImageSpatialSupportMicrons, ...
        superimposedRGBopticalImageSpatialSupportMicrons, ...
        superimposedRGBopticalImage, superimposedRGBopticalImageAlpha)
end


% Superimpose an optical PSF
if (~isempty(superimposedPSF))
    superimposeThePSF(obj, axesHandle, domain, superimposedPSF, ...
        superimposedPSFcolorMap, superimposedPSFcontourLineColor, superimposedPSFcontourLineWidth);
end

hold(axesHandle, 'off');

% Set appropriate colormap
if (isempty(activation))
    % Colormap for visualization of cone types
    if (labelCones)
        cMap = [obj.lConeColor; obj.mConeColor; obj.sConeColor; obj.kConeColor];
    elseif (~isempty(labelConesWithIndices))
        cMap = [obj.lConeColor; obj.mConeColor; obj.sConeColor; obj.kConeColor; [0.85 0.85 0.85]];
    else
        cMap = 0.4*ones(4,3);
    end
else
    % Colormap for visualization of activity
    if (isempty(cMap))
        cMap = gray(numel(obj.coneRFspacingsDegs)); %brewermap(numel(obj.coneRFspacingsDegs), '*greys');
    end

    if (ischar(backgroundColor) && strcmp(backgroundColor, 'mean of color map'))
        midRow = round(size(cMap,1)/2);
        backgroundColor = squeeze(cMap(midRow,:));
    elseif (isempty(backgroundColor))
        backgroundColor = squeeze(cMap(1,:));
    end
end

if (~isempty(activation))
    if (verticalColorBar) || (horizontalColorBar) || (verticalColorBarInside) || (horizontalColorBarInside)
        colorBarTicks = [0.00 0.25 0.5 0.75 1.0];
        colorBarTickLabels = cell(1, numel(colorBarTicks));
        colorBarTickLevels = activationRange(1) + (activationRange(2)-activationRange(1)) * colorBarTicks;

        for k = 1:numel(colorBarTicks)
            if (max(abs(colorBarTickLevels)) >= 10)
                colorBarTickLabels{k} = sprintf('%2.0f %s', colorBarTickLevels(k), colorBarTickLabelPostFix);
            elseif (max(abs(colorBarTickLevels)) >= 1)
                colorBarTickLabels{k} = sprintf('%2.1f %s', colorBarTickLevels(k), colorBarTickLabelPostFix);
            elseif (max(abs(colorBarTickLevels)) >= 0.1)
                colorBarTickLabels{k} = sprintf('%2.2f %s', colorBarTickLevels(k), colorBarTickLabelPostFix);
            else
                colorBarTickLabels{k} = sprintf('%2.3f %s', colorBarTickLevels(k), colorBarTickLabelPostFix);
            end
        end

        if (isempty(colorbarFontSize))
            colorbarFontSize = fontSize/2;
        end

        if (verticalColorBar)
            colorbar(axesHandle, 'eastOutside', 'Ticks', colorBarTicks, 'TickLabels', colorBarTickLabels, ...
                'Color', colorbarTickLabelColor);
        elseif (verticalColorBarInside)
            colorbar(axesHandle, 'east', 'Ticks', colorBarTicks, 'TickLabels', colorBarTickLabels, ...
                'Color', colorbarTickLabelColor,  'FontWeight', 'Bold', 'FontSize', colorbarFontSize, 'FontName', 'Spot mono');
        elseif (horizontalColorBar)
            colorbar(axesHandle,'northOutside', 'Ticks', colorBarTicks, 'TickLabels', colorBarTickLabels, ...
                'Color', colorbarTickLabelColor);
        elseif (horizontalColorBarInside)
            colorbar(axesHandle,'north', 'Ticks', colorBarTicks, 'TickLabels', colorBarTickLabels, ...
                'Color', colorbarTickLabelColor,  'FontWeight', 'Bold', 'FontSize', colorbarFontSize, 'FontName', 'Spot mono');
        end
    else
        colorbar(axesHandle, 'off');
    end
else
    if (verticalDensityColorBar)
        colorBarTicks = densityContourLevels;
        colorBarTickLabels = colorBarTicks;
        colorbar(axesHandle, 'eastOutside', 'Ticks', colorBarTicks, 'TickLabels', colorBarTickLabels);
    else
        colorbar(axesHandle, 'off');
    end
end


if (~isempty(densityColorMap)) && (densityContourOverlay)
    colormap(axesHandle, densityColorMap);
    set(axesHandle, 'CLim', [min(densityContourLevels(:)) max(densityContourLevels(:))]);
else
    colormap(axesHandle, cMap);
    set(axesHandle, 'CLim', [0 1]);
end


if (isempty(domainVisualizationTicks))
    xo = (xRange(1)+xRange(2))/2;
    xx = xRange(2)-xRange(1);
    yo = (yRange(1)+yRange(2))/2;
    yy = yRange(2)-yRange(1);
    ticksX = xo + xx*0.5*[-0.75 0 0.75];
    ticksY = yo + yy*0.5*[-0.75 0 0.75];

    signX = sign(ticksX);
    signY = sign(ticksY);
    ticksX = abs(ticksX);
    ticksY = abs(ticksY);

    if (xx > 10)
        domainVisualizationTicks.x = round(ticksX);
    elseif (xx > 5)
        domainVisualizationTicks.x = round(ticksX*10)/10;
    elseif (xx > 1)
        domainVisualizationTicks.x = round(ticksX*100)/100;
    else
        domainVisualizationTicks.x = round(ticksX*1000)/1000;
    end

    if (yy > 10)
        domainVisualizationTicks.y = round(ticksY);
    elseif (yy > 5)
        domainVisualizationTicks.y = round(ticksY*10)/10;
    elseif (yy > 1)
        domainVisualizationTicks.y = round(ticksY*100)/100;
    else
        domainVisualizationTicks.y = round(ticksY*1000)/1000;
    end

    domainVisualizationTicks.x = signX .* domainVisualizationTicks.x;
    domainVisualizationTicks.y = signY .* domainVisualizationTicks.y;
end

domainVisualizationTicks.x = domainVisualizationTicks.x(isfinite(domainVisualizationTicks.x));
domainVisualizationTicks.y = domainVisualizationTicks.y(isfinite(domainVisualizationTicks.y));

if (strcmp(domain, 'microns'))
    domainVisualizationTicks.x = sign(domainVisualizationTicks.x) .* round(abs(domainVisualizationTicks.x));
    domainVisualizationTicks.y = sign(domainVisualizationTicks.y) .* round(abs(domainVisualizationTicks.y));
end

domainVisualizationTicks.x = unique(domainVisualizationTicks.x);
domainVisualizationTicks.y = unique(domainVisualizationTicks.y);

set(axesHandle, 'XTick', domainVisualizationTicks.x, 'YTick', domainVisualizationTicks.y);

box(axesHandle, 'on');
if (~isempty(figureBackgroundColor))
    set(figureHandle, 'Color', figureBackgroundColor);
end

switch (domain)
    case 'degrees'
        if (~noXlabel)
            if (labelRetinalMeridians)
                if (strcmp(obj.whichEye, 'right eye'))
                    leftMeridianName = 'temporal retina';
                    rightMeridianName = 'nasal retina';
                else
                    leftMeridianName = 'nasal retina';
                    rightMeridianName = 'temporal retina';
                end
                xlabel(axesHandle, sprintf('\\color{red}%s    \\color{black} eccentricity, x (degrees)  \\color[rgb]{0 0.7 0} %s', ...
                    leftMeridianName, rightMeridianName));
            else
                xlabel(axesHandle, 'eccentricity, x (degrees)');
            end
        end
        if (~noYlabel)
            if (labelRetinalMeridians)
                ylabel(axesHandle, sprintf('%s  < = = = = = |    eccentricity, y (degrees)    | = = = = =  > %s', ...
                    'superior retina', 'inferior retina'));
            else
                ylabel(axesHandle, 'eccentricity, y (degrees)');
            end
        end
        minTickIncrement = visualizationTickMinIncrement(domainVisualizationTicks);

        if (minTickIncrement >= 0.1)
            set(axesHandle, 'XTickLabel', sprintf('%1.1f\n', domainVisualizationTicks.x), ...
                'YTickLabel', sprintf('%1.1f\n', domainVisualizationTicks.y));
        else
            set(axesHandle, 'XTickLabel', sprintf('%1.2f\n', domainVisualizationTicks.x), ...
                'YTickLabel', sprintf('%1.2f\n', domainVisualizationTicks.y));
        end

    case 'microns'
        if (~noXlabel)
            if (labelRetinalMeridians)
                if (strcmp(obj.whichEye, 'right eye'))
                    leftMeridianName = '(temporal)';
                    rightMeridianName = '(nasal)';
                else
                    leftMeridianName = '(nasal)';
                    rightMeridianName = '(temporal)';
                end
                xlabel(axesHandle, sprintf('\\color{red}%s    \\color{black} eccentricity, x (um)   \\color[rgb]{0 0.7 0} %s', ...
                    leftMeridianName, rightMeridianName));
            else
                xlabel(axesHandle, 'eccentricity, x (microns)');
            end
        end
        if (~noYlabel)
            if (labelRetinalMeridians)
                upperMeridianName = '(inferior)';
                lowerMeridianName = '(superior)';
                ylabel(axesHandle, sprintf('\\color{blue}%s    \\color{black} eccentricity, y (um)   \\color[rgb]{0.6 0.6 0.4} %s', ...
                    lowerMeridianName, upperMeridianName));
            else
                ylabel(axesHandle, 'eccentricity, y (microns)');
            end
        end
        minTickIncrement = visualizationTickMinIncrement(domainVisualizationTicks);
        if (minTickIncrement >= 1)
            set(axesHandle, 'XTickLabel', sprintf('%1.0f\n', domainVisualizationTicks.x), ...
                'YTickLabel', sprintf('%1.1f\n', domainVisualizationTicks.y));
        else
            set(axesHandle, 'XTickLabel', sprintf('%1.1f\n', domainVisualizationTicks.x), ...
                'YTickLabel', sprintf('%1.2f\n', domainVisualizationTicks.y));
        end
end

% User can set plotTitle to false, empty or a character string.
if (iscell(plotTitle) || ~isempty(plotTitle))
    title(axesHandle, plotTitle, 'Color', plotTitleColor, ...
        'FontSize', plotTitleFontSize, ...
        'FontWeight', plotTitleFontWeight);
else
    if (numel(obj.coneDensities) == 4)
        title(axesHandle,sprintf('L (%2.1f%%), M (%2.1f%%), S (%2.1f%%), K (%2.1f%%), N = %d', ...
            100*obj.coneDensities(1), ...
            100*obj.coneDensities(2), ...
            100*obj.coneDensities(3), ...
            100*obj.coneDensities(4), ...
            conesNum), 'Color', plotTitleColor, ...
            'FontSize', plotTitleFontSize, ...
            'FontWeight', plotTitleFontWeight);
    else
        title(axesHandle,sprintf('L (%2.1f%%), M (%2.1f%%), S (%2.1f%%), N = %d', ...
            100*obj.coneDensities(1), ...
            100*obj.coneDensities(2), ...
            100*obj.coneDensities(3), ...
            conesNum), 'Color', plotTitleColor, ...
            'FontSize', plotTitleFontSize, ...
            'FontWeight', plotTitleFontWeight);
    end
end

if (~isempty(textDisplay))
    dx = 0.45*(xRange(2)-xRange(1));
    dy = 0.04*(yRange(2)-yRange(1));
    if (isempty(textDisplayColor))
        textDisplayColor = 1-backgroundColor;
    end
    text(axesHandle, xRange(1)+dx, yRange(1)+dy, textDisplay, ...
        'FontSize', 16, 'Color', textDisplayColor, 'BackgroundColor', backgroundColor);
end

% Finalize plot
xtickangle(axesHandle, 0);
set(axesHandle, 'Color', backgroundColor);
axis(axesHandle, 'xy');
axis(axesHandle, 'equal');
set(axesHandle, 'XLim', xRange, 'YLim', yRange,'FontSize', fontSize, 'FontAngle', fontangle);

if (~isempty(figureFormat))
    PublicationReadyPlotLib.applyFormat(axesHandle,figureFormat);
end


drawnow;
end

function minTickIncrement = visualizationTickMinIncrement(domainVisualizationTicks)
tickIncrements = [abs(diff(domainVisualizationTicks.x(:)')) abs(diff(domainVisualizationTicks.y(:)'))];
if (isempty(tickIncrements))
    minTickIncrement = inf;
else
    minTickIncrement = min(tickIncrements);
end
end

%% Method to superimpose an optical PSF on top of the mosaic
function superimposeThePSF(obj, axesHandle, visualizationDomain, thePSFData, theColorMap, contourLineColor, contourLineWidth)


if (strcmp(visualizationDomain, 'microns'))
    if (isfield(thePSFData, 'supportXmicrons'))
        xSupport  = thePSFData.supportXmicrons + obj.eccentricityMicrons(1);
        ySupport  = thePSFData.supportYmicrons + obj.eccentricityMicrons(2);
    else
        % Convert spatial support in microns to degs
        xSupport  = obj.distanceDegreesToDistanceMicronsForCmosaic(thePSFData.supportXdegs + obj.eccentricityDegs(1));
        ySupport  = obj.distanceDegreesToDistanceMicronsForCmosaic(thePSFData.supportYdegs + obj.eccentricityDegs(2));
    end
else
    xSupport = thePSFData.supportXdegs + obj.eccentricityDegs(1);
    ySupport = thePSFData.supportYdegs + obj.eccentricityDegs(2);
end

if (isempty(theColorMap))
    theColorMap = brewermap(1024,'blues');
end

alpha = 0.5;
if (isempty(contourLineColor))
    contourLineColor=[0.2 0.2 0.2];
end

cMosaic.semiTransparentContourPlot(axesHandle, ...
    xSupport, ySupport, ...
    thePSFData.data/max(thePSFData.data(:)), ...
    0.05:0.15:0.95, theColorMap, alpha, contourLineColor, ...
    'lineWidth', contourLineWidth);
end


%% Method to superimpose an optical image on top of the mosaic
function superimposeTheOpticalImage(obj, axesHandle, visualizationDomain, ...
    theOI, superimposedRGBimageAlpha)

% Get the rgb value
theOpticalImageRGB = oiGet(theOI, 'rgb');

% Obtain spatial support in microns
theSpatialSupportMeters = oiGet(theOI, 'spatial support');

% Obtain spatial support in microns
xSupportMicrons = squeeze(theSpatialSupportMeters(1,1:end,1)) * 1e6;
ySupportMicrons = squeeze(theSpatialSupportMeters(1:end,1,2)) * 1e6;

% Render the RGBimage
superimposeRGBopticalImage(obj,axesHandle, visualizationDomain, ...
    xSupportMicrons, ySupportMicrons, theOpticalImageRGB, superimposedRGBimageAlpha);
end


function superimposeRGBopticalImage(obj, axesHandle, visualizationDomain, ...
    xSupport, ySupport, theRGBimage, theRGBimageAlpha)

if (strcmp(visualizationDomain, 'degrees'))
    % Convert spatial support in microns to degs
    xSupport  = obj.distanceMicronsToDistanceDegreesForCmosaic(xSupport);
    ySupport  = obj.distanceMicronsToDistanceDegreesForCmosaic(ySupport);
end

% Translate to position
if ((ischar(obj.opticalImagePositionDegs))&&(strcmp(obj.opticalImagePositionDegs, 'mosaic-centered')))
    if (strcmp(visualizationDomain, 'degrees'))
        xSupport = xSupport + obj.eccentricityDegs(1);
        ySupport = ySupport + obj.eccentricityDegs(2);
    else
        xSupport = xSupport + obj.eccentricityMicrons(1);
        ySupport = ySupport + obj.eccentricityMicrons(2);
    end
else
    % Translate to custom position
    x0 = obj.opticalImagePositionDegs(1);
    y0 = obj.opticalImagePositionDegs(2);
    if (strcmp(visualizationDomain, 'microns'))
        % Convert degs to microns
        x0  =  obj.distanceMicronsToDistanceDegreesForCmosaic(x0);
        y0  =  obj.distanceMicronsToDistanceDegreesForCmosaic(y0);
    end
    xSupport = xSupport + x0;
    ySupport = ySupport + y0;
end

% Superimpose the RGB image
imPlot = image(axesHandle, xSupport, ySupport, flipud(theRGBimage));

% Make it semi-transparent
imPlot.AlphaData = theRGBimageAlpha;
end







%% Key rendering function.  Could be used by coneMosaicRect, too, I think
function renderPatchArray(axesHandle, apertureShape, apertureRadii, rfCoords, ...
    faceColors, edgeColor, lineWidth, faceAlpha, edgeAlpha)
% Called multiple times to render each of the different cone classes
%
% In principle, the parameters could be derived from a coneMosaicRect,
% too so that this could be the visualization routine for that class.
%

conesNum = numel(apertureRadii);
if (conesNum == 0)
    return;
end

verticesPerCone = numel(apertureShape.x);
verticesList = zeros(verticesPerCone * conesNum, 2);
facesList = [];

if (numel(faceColors) == 1)
    colors = repmat(faceColors, [verticesPerCone*conesNum 1]);
else
    colors = [];
end

for coneIndex = 1:conesNum
    idx = (coneIndex - 1) * verticesPerCone + (1:verticesPerCone);
    verticesList(idx, 1) = apertureShape.x*apertureRadii(coneIndex) + rfCoords(coneIndex,1);
    verticesList(idx, 2) = apertureShape.y*apertureRadii(coneIndex) + rfCoords(coneIndex,2);
    if ((numel(faceColors) == conesNum)&& (conesNum > 1))
        colors = cat(1, colors, repmat(faceColors(coneIndex), [verticesPerCone 1]));
    end
    facesList = cat(1, facesList, idx);
end

S.Vertices = verticesList;
S.Faces = facesList;
S.FaceVertexCData = colors;
S.FaceColor = 'flat';
S.EdgeColor = edgeColor;
S.FaceAlpha = faceAlpha;
S.EdgeAlpha = edgeAlpha;
S.LineWidth = lineWidth;
patch(S, 'Parent', axesHandle);
end
