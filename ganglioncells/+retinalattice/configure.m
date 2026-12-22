function p = configure(sourceLatticeSizeDegs, neuronType, whichEye)
    
    % Validate input
    validNeuronTypes = retinalattice.validvalues.neuronTypes;
    validEyes = retinalattice.validvalues.eyes; 
    assert(ismember(neuronType, validNeuronTypes), sprintf('Unknown neuron type: ''%s''.', neuronType));
    assert(ismember(whichEye, validEyes), sprintf('Unknown eye: ''%s''.', whichEye));
    
    % Lattice gallery directory
    %
    % 12/22/26 dhb: The gallery is now under isetbio/local (see
    % retinalattice.galleryDir) rather than in data/datafiles/cones/lattices
    % and data/datafiles/rgc/lattices. Generated lattices and their
    % *_progress.mat files were landing in the tracked part of the
    % repository as untracked files, which can block a pull.
    p.latticeGalleryDir = retinalattice.galleryDir(neuronType);
    switch (neuronType)
        case 'cones'
            lambdaMinMicrons = 2.15; % This will give peak density of 250,000 cones/mm2
        case 'midget ganglion cells'
            lambdaMinMicrons = 2.15; % This will give peak density of 250,000 cones/mm2
        case 'ipRGCs'
            lambdaMinMicrons = 200;  % This will give peak density of 50 ipRGCs/mm2
    end

    % Patch filename (history of positions)
    if (sourceLatticeSizeDegs >= 10)
        p.patchSaveFileName = sprintf('%s_%s_%1.0fdeg_mosaic_progress.mat', ...
            strrep(whichEye, ' ', '_'), strrep(neuronType, ' ', '_'), sourceLatticeSizeDegs);
    else
        p.patchSaveFileName = sprintf('%s_%s_%1.2fdeg_mosaic_progress.mat', ...
            strrep(whichEye, ' ', '_'), strrep(neuronType, ' ', '_'), sourceLatticeSizeDegs);
    end
    
    % Patch filename (final positions only)
    p.patchFinalPositionsSaveFileName = strrep(p.patchSaveFileName, '_progress', '');
    
    % Radnom number generator seed
    p.rng = 1;
    
    % Max number of iterations
    p.maxIterations = 3*1000;
    
    % Save positions every 5 iterations
    p.iterationIntervalForSavingPositions = 5;
    
    % Terminate iterative method if we achieve at least this mesh quality level
    p.minHexQualityForTermination = 0.84;
    
    % Percetile of q-distribution that we track for convergence
    p.qDistPercentile = 0.8;
    
    % How often to query user whether to terminate iterations
    % p.queryUserIntervalMinutes = 60*12;
    
    % Tolerance for moving point back to elliptical domain
    p.lambdaMinMicrons = lambdaMinMicrons; % This will give peak density of 250,000 cones/mm2
    p.borderTolerance = 0.001 * p.lambdaMinMicrons;
    
    % Terminate loop if rfs move less than this positional tolerance 
    p.dTolerance = 1.0e-4 * p.lambdaMinMicrons;
    
    % Do not trigger Delayun triangularization if < 5 iterations since last one
    p.minIterationsBeforeRetriangulation = 5;
    
    % Trigger Delayun triangularization if > 30 iterations since last one
    p.maxIterationsBeforeRetriangulation = 15;
    
    % Trigger Delayun triangularization if rfmovement exceeds this tolerance
    p.maxMovementPercentile = 30;
    
    % Function handle for domain
    p.domainFunction = @ellipticalDomainFunction;
    
    % Function handle for fast lookup of rf spacing at queried positions
    p.rfSpacingFastFunction = @rfSpacingFromTable;
    
    % Samples for the logarithmically sampled eccentricity lookup table
    p.eccentricityLookUpTableSamplesNum = 64; % 48; 96 %48*2;
    
    % Function handle for computing exact rf spacing at queried positions
    switch (neuronType)
        case 'cones'
            p.rfSpacingExactFunction = @coneSpacingFunction;
        case 'midget ganglion cells'
            p.rfSpacingExactFunction = @midgetRGCSpacingFunction;
        case 'ipRGCs'
            p.rfSpacingExactFunction = @ipRGCSpacingFunction;
    end
    
end

function [rfSpacingMicrons, eccentricitiesMicrons] = ipRGCSpacingFunction(rfPosMicrons, whichEye, useParfor)
    [~, rfSpacingMMs] = RGCmodels.Watson.compute.rfSpacingAtRetinalPositions(...
        whichEye, rfPosMicrons, 'ipRGCs', useParfor);
    
    rfSpacingMicrons = 1e3 * rfSpacingMMs(:); 
    eccentricitiesMicrons = sqrt(sum(rfPosMicrons .^ 2, 2));
end

function [rfSpacingMicrons, eccentricitiesMicrons] = midgetRGCSpacingFunction(rfPosMicrons, whichEye, useParfor)
    [~, rfSpacingMMs] = RGCmodels.Watson.compute.rfSpacingAtRetinalPositions(...
        whichEye, rfPosMicrons, 'midget ganglion cells', useParfor);
    
    rfSpacingMicrons = 1e3 * rfSpacingMMs(:); 
    eccentricitiesMicrons = sqrt(sum(rfPosMicrons .^ 2, 2));
end

function [rfSpacingMicrons, eccentricitiesMicrons] = coneSpacingFunction(rfPosMicrons, whichEye, useParfor)
    [~, rfSpacingMMs] = RGCmodels.Watson.compute.rfSpacingAtRetinalPositions(...
        whichEye, rfPosMicrons, 'cones', useParfor);
    
    rfSpacingMicrons = 1e3 * rfSpacingMMs(:); 
    eccentricitiesMicrons = sqrt(sum(rfPosMicrons .^ 2, 2));
end

function distances = ellipticalDomainFunction(rfPositions, radius)
    ellipseAxes = [1 1.2247];
    xx = rfPositions(:, 1);
    yy = rfPositions(:, 2);
    radii = sqrt((xx / ellipseAxes(1)) .^ 2 + (yy / ellipseAxes(2)) .^ 2);
    distances = radii - radius;
end

function rfSpacingMicrons = rfSpacingFromTable(rfPositions, tabulatedEccXYMicrons, tabulatedSpacingInMicrons)
    measuresNum = 9;
    [D, I] = pdist2(tabulatedEccXYMicrons, rfPositions, 'euclidean', 'Smallest', measuresNum);

    if (measuresNum > 1)
        totalD = sum(D,1);
        b = zeros(measuresNum, size(D,2));
        for k = 1:measuresNum
            b(k,:) = (totalD - D(k,:)) ./ totalD;
        end
        meanSpacing = sum(b.*tabulatedSpacingInMicrons(I),1); % b1 .* tabulatedSpacingInMicrons(I(1,:)) + b2 .* tabulatedSpacingInMicrons(I(2,:));
    else
        meanSpacing = tabulatedSpacingInMicrons(I);
    end
    
    rfSpacingMicrons = meanSpacing';
end
