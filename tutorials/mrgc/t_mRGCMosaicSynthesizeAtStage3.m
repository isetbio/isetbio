function t_mRGCMosaicSynthesizeAtStage3(options)
% Denovo synthesis of an mRGC mosaic at different sub-stages of cone-to-mRGC RF surround connectivity (stage 3)
% SkipFile
% UTTBSkip
%
% Syntax:
%   t_mRGCMosaicSynthesizeAtStage3();
%
% Description:
%   Demonstrates how to generate an mRGC mosaic at stage 3A, 3B, or 3C of connectivity
%
%  This is set up with key/value pairs that demonstate how to select different
%  options. Different choices are illustrated in the examples
%  in the source code.
%
% Optional key/value pairs
%    See source code arguments block for a list of key/value pairs.

% History:
%    08/28/25  NPC  Wrote it.

% Examples:
%{
    % ETTBSkip
    %
    % NOTE: To run any RGC-related ISETBio code, such as this tutorial, users must follow
    % the directions discribed in:
    %    https://github.com/isetbio/isetbio/wiki/Retinal-ganglion-cell-(RGC)-mosaics
    % under section "Configuring ISETBio to access RGC resources and run RGC simulations"
    %

    % Only visualize the surround optimization grid 
    t_mRGCMosaicSynthesizeAtStage3(...
        'rgcMosaicName', 'JCNpaperNasal2DegsTinyMosaic', ...
        'onlyVisualizeOptimizationGrid', true);

    % Only visualize the optics at the optimization grid
    t_mRGCMosaicSynthesizeAtStage3(...
        'rgcMosaicName', 'JCNpaperNasal2DegsTinyMosaic', ...
        'onlyVisualizeOpticsAtOptimizationGrid', true);

    
    % Compute input cone mosaic STF responses (stage 3A)
    % ETTBSkip
    t_mRGCMosaicSynthesizeAtStage3(...
        'rgcMosaicName', 'JCNpaperNasal2DegsTinyMosaic', ...
        'regenerateMosaicAtStage3A', true);

    
    % Derive optimized surround pooling functions for L-cone dominated mRGCs (stage 3B)
    % ETTBSkip
    t_mRGCMosaicSynthesizeAtStage3(...
        'rgcMosaicName', 'JCNpaperNasal2DegsTinyMosaic', ...
        'regenerateMosaicAtStage3B', true, ...
        'centerConeDominanceToOptimize', cMosaic.LCONE_ID);

    
    % Derive optimized surround pooling functions for M-cone dominated mRGCs (stage 3B)
    % ETTBSkip
    t_mRGCMosaicSynthesizeAtStage3(...
        'rgcMosaicName', 'JCNpaperNasal2DegsTinyMosaic', ...
        'regenerateMosaicAtStage3B', true, ...
        'centerConeDominanceToOptimize', cMosaic.MCONE_ID);


    % Inspect derived surround pooling functions for L-cone dominated mRGCs
    t_mRGCMosaicSynthesizeAtStage3(...
        'rgcMosaicName', 'JCNpaperNasal2DegsTinyMosaic', ...
        'inspectMosaicAtStage3B', true, ...
        'centerConeDominanceToInspect', cMosaic.LCONE_ID);

   
    % Inspect derived surround pooling functions for M-cone dominated mRGCs
    % ETTBSkip
    t_mRGCMosaicSynthesizeAtStage3(...
        'rgcMosaicName', 'JCNpaperNasal2DegsTinyMosaic', ...
        'inspectMosaicAtStage3B', true, ...
        'centerConeDominanceToInspect', cMosaic.MCONE_ID);

    
    % Inspect the surround pooling interpolation grid
    % ETTBSkip
    t_mRGCMosaicSynthesizeAtStage3(...
        'rgcMosaicName', 'JCNpaperNasal2DegsTinyMosaic', ...
        'inspectSurroundPoolingInterpolationGrid', true);

    
    % Synthesize the compute-ready mosaic by interpolating the derived
    % surround cone poolings and deriving surround weights for all cells in
    % the synthesized mRGCMosaic
    % ETTBSkip
    t_mRGCMosaicSynthesizeAtStage3(...
        'rgcMosaicName', 'JCNpaperNasal2DegsTinyMosaic', ...
        'regenerateMosaicAtStage3C', true);


    % Visualize the center/surround cone pooling maps of synthesized cells
    t_mRGCMosaicSynthesizeAtStage3(...
        'rgcMosaicName', 'JCNpaperNasal2DegsTinyMosaic', ...
        'visualizeCenterSurroundConePoolingMapsOfSynthesizedCells', true);


    % Synthesize the mosaic at 25 degs (temporal retinal, equivalent to 6.75mm,
    % where the Field et al (2010) cone inputs to mRGCs were measured)
    % Note that 6.75 mm in the macaque retina, corresponds to 30 degrees in the macaque retina.
    % Compute input cone mosaic STF responses (stage 3A)

    % Only the even or odd optimization positions
    % ETTBSkip
    t_mRGCMosaicSynthesizeAtStage3(...
        'rgcMosaicName', 'JCNpaperTemporal25DegsMosaic', ...
        'regenerateMosaicAtStage3A', true, ...
        'positionSetToCompute', 'odd', ...
        'visualizeOptimizationGridOnTopOfMosaic', true);

    % Derive optimized surround pooling functions (even or odd positions) (stage 3B)
    % ETTBSkip
    t_mRGCMosaicSynthesizeAtStage3(...
        'rgcMosaicName', 'JCNpaperTemporal25DegsMosaic', ...
        'regenerateMosaicAtStage3B', true, ...
        'computeSelectOptimizationPositionIndices', [1]);


%}


arguments
    % ---- Mosaic specifiers for the surround connected mRGC mosaic to be synthesized/visualized---

    % See RGCMosaicConstructor.helper.utils.initializeRGCMosaicGenerationParameters
    % for what is available and to add new mosaics
    options.rgcMosaicName (1,:) char = 'JCNpaperNasal2DegsTinyMosaic';

    % ---- Which species to employ ----
    % Choose between {'macaque', 'human'}. If 'macaque' is chosen, the input
    % cone mosaic has a 1:1 L/M cone ratio.
    options.coneMosaicSpecies  (1,:) char {mustBeMember(options.coneMosaicSpecies,{'human','macaque'})} = 'human';


    % ----- Which subject optics to employ -----
    options.opticsSubjectName (1,:) ...
        char ...
        {...
        mustBeMember(options.opticsSubjectName, ...
        { ...
        'JCNpaperDefaultSubject' ...
        'JCNpaperSecondSubject' ...
        'VSS2024TalkFirstSubject' ...
        'VSS2024TalkSecondSubject' ...
        'JCNpaperStrehlRatio_0.87' ...
        'JCNpaperStrehlRatio_0.72' ...
        'JCNpaperStrehlRatio_0.59' ...
        'JCNpaperStrehlRatio_0.60' ...
        'JCNpaperStrehlRatio_0.27' ...
        'JCNpaperStrehlRatio_0.23' ...
        'JCNpaperStrehlRatio_0.21' ...
        'JCNpaperStrehlRatio_0.19' ...
        'JCNpaperStrehlRatio_0.09' ...
        } ...
        ) ...
        } ...
        = 'JCNpaperDefaultSubject';


    % ------ targetVisualSTF options ----
    % Options are : {'default', 'x1.3 RsRcRatio'}
    % These are with respect to the macaque data of the Croner & Kaplan '95 study
    % 'default': target the mean Rs/Rc, and the mean Ks/Kc (Rs/Rc)^2
    % See RGCMosaicConstructor.helper.surroundPoolingOptimizerEngine.generateTargetVisualSTFmodifiersStruct
    % for all existing options
    options.targetVisualSTFdescriptor (1,:) char = 'default';

    % Which center cone dominance to derive surround cone pooling function
    % for. Choose from {cMosaic.LCONE_ID cMosaic.MCONE_ID}
    options.centerConeDominanceToOptimize (1,1) double = cMosaic.LCONE_ID;

    % Which center cone dominance to inspect surround cone pooling function
    % for. Choose from {cMosaic.LCONE_ID cMosaic.MCONE_ID}
    options.centerConeDominanceToInspect (1,1) double = cMosaic.LCONE_ID;

    % Which center cone numerosity to inspect surround cone pooling function
    % for. Empty results in all cone numerosities
    options.centerConeNumerosityToInspect (1,:) double = []

    % Only compute select optimization position indices.
    % If this is non-empty, the 'positionSetToCompute' is ignored
    options.computeSelectOptimizationPositionIndices (1,:) double = [];

    % Which set of optimization position to compute in the run
    options.positionSetToCompute (1,:) char {mustBeMember(options.positionSetToCompute,{'full','even', 'odd', '1/3', '2/3', '3/3', '1/4', '2/4', '3/4', '4/4'})} = 'full';

    % Source of initial surround optimization values
    % Choose from {'none', 'imported exact match', 'imported closest match', or 'skip if previous file exists'}
    % - 'none', to load the default values
    % - 'imported exact match', to check if this position has been previously optimized and if it has,
    %    load those optimization values for the re-optimization
    % - 'imported closest match' to check if a similar numerosity or a different center cone dominance has been optimized at the tested
    %    position, and if it has, load  those optimization values for the re-optimization
    % - 'skip if previous file exists' to check if this position has been previously optimized and if it has, skip re-optimization
    options.initialSurroundOptimizationValuesSource (1,:) char {mustBeMember(options.initialSurroundOptimizationValuesSource, {'none', 'imported exact match', 'imported closest match', 'skip if previous file exists'})} = 'imported closest match';

    % ---- Choices of actions to perform ----
    % Whether to regenerate the mosaic at stage3A
    % (computation of input cone mosaic STF responses)
    options.regenerateMosaicAtStage3A (1,1) logical = true;

    % Whether to regenerate the mosaic at stage3B
    % (determine optimized surround cone pooling functions so as to yield C&K '95 macaque Rs/Rc intS/C ratios
    % appropriate for  the mosaic's eccentricity)
    options.regenerateMosaicAtStage3B (1,1) logical = false;

    % Inspect the optimized surround pooling functions
    options.inspectMosaicAtStage3B (1,1) logical = false;

    % Inspect the interpolation grid for the surround pooling computation
    options.inspectSurroundPoolingInterpolationGrid (1,1) logical = false;

    % Whether to regenerate the mosaic at stage3C. This is the compute-ready mosaic
    options.regenerateMosaicAtStage3C (1,1) logical = false;


    % How many parallel pool workers to use
    options.AppleSiliconParPoolSize (1,:) char {mustBeMember(options.AppleSiliconParPoolSize, {'extreme', 'half max'})} = 'half max';

    % ---- Visualization options ----

    % Stage 3A visualizations (input cone mosaic STF responses)
    % Whether to visualize the optimization of the PSF Strehl ratio
    options.visualizeStrehlRatioOptimization (1,1) logical = false;

    % Whether to visualize the employed PSF
    options.visualizeEmployedPSF (1,1) logical = false;

    % Whether to visualize the input cone mosaic responses during their computation
    options.visualizeInputConeMosaicSTFResponseSequences (1,1) logical = false;

    options.visualizeSamplingPositionsForUncroppedMosaic (1,1) logical = false;
    options.visualizeSpatialRelationshipToSourceMosaic (1,1) logical = false;

    % Stage 3B visualizations (surround pooling function derivation)
    options.visualizeFullAndMaximalExcursionSTF (1,1) logical = false;
    options.visualizeGaussianFitToCenterSTF (1,1) logical = false;

    % Stage 3C visualizations (surround pooling function interpolation)
    options.visualizeOptimizationGridOnTopOfMosaic (1,1) logical = false;
    options.visualizeSurroundConeWeightsInterpolationProcess (1,1) logical = false;

    % Inspect center/surround cone pooling maps of synthesized mRGCs
    options.visualizeCenterSurroundConePoolingMapsOfSynthesizedCells (1,1) logical = false;

    % Only visualize the optimizationGrid
    options.onlyVisualizeOptimizationGrid (1,1) logical = false;

    % Only visualize the employed optics at the nodes of the optimizationGrid
    options.onlyVisualizeOpticsAtOptimizationGrid (1,1) logical = false;
    options.rgcMosaicSizeCoVisualizedWithOpticsAtOptimizationPositions (1,1) double = 1.0;

    % Whether to generate separate figures for each component (better for figures in a paper)
    % or a single PDF with all components in a panel array. Summary PDFs have
    % unique names for each visualized location.
    % Non-summary PDFs get overriden for each visualized location (but the code
    % pauses at each location).
    % This flag has an effect only for Stage 3B (inspection of optimized
    % surround cone pooling functions)
    options.summaryInsteadOfSeparateInspectionFigures (1,1) logical = true;

    % Whether to close previously open figures
    options.closeOpenFigures (1,1) logical = true;

end  % arguments

% Set flags from key/value pairs

% Mosaic specifiers for selecting a previously synthesized center-connected mRGC mosaic
rgcMosaicName = options.rgcMosaicName;
coneMosaicSpecies = options.coneMosaicSpecies;
opticsSubjectName = options.opticsSubjectName;
targetVisualSTFdescriptor = options.targetVisualSTFdescriptor;

% Center cone dominance for which to derive surround pooling functions
centerConeDominanceToOptimize = options.centerConeDominanceToOptimize;

% Center cone dominance for which to inspect the derived surround pooling functions
centerConeDominanceToInspect = options.centerConeDominanceToInspect;

% Center cone numerosity for which to inspect the derived surround pooling functions
centerConeNumerosityToInspect = options.centerConeNumerosityToInspect;

% Only compute select optimization position indices
computeSelectOptimizationPositionIndices = options.computeSelectOptimizationPositionIndices;

% Which positions subset (or full set) to compute in this run
positionSetToCompute = options.positionSetToCompute;

% Source of initial surround optimization values
initialSurroundOptimizationValuesSource = options.initialSurroundOptimizationValuesSource;

% Actions to perform
regenerateMosaicAtStage3A = options.regenerateMosaicAtStage3A;
regenerateMosaicAtStage3B = options.regenerateMosaicAtStage3B;
inspectMosaicAtStage3B = options.inspectMosaicAtStage3B;
inspectSurroundPoolingInterpolationGrid = options.inspectSurroundPoolingInterpolationGrid;
regenerateMosaicAtStage3C = options.regenerateMosaicAtStage3C;
visualizeCenterSurroundConePoolingMapsOfSynthesizedCells = options.visualizeCenterSurroundConePoolingMapsOfSynthesizedCells;

% Visualization options
onlyVisualizeOpticsAtOptimizationGrid = options.onlyVisualizeOpticsAtOptimizationGrid;
rgcMosaicSizeCoVisualizedWithOpticsAtOptimizationPositions = options.rgcMosaicSizeCoVisualizedWithOpticsAtOptimizationPositions;
onlyVisualizeOptimizationGrid = options.onlyVisualizeOptimizationGrid;

% Stage 3A visualizations
visualizeEmployedPSF = options.visualizeEmployedPSF;
visualizeStrehlRatioOptimization = options.visualizeStrehlRatioOptimization;
visualizeInputConeMosaicSTFResponseSequences = options.visualizeInputConeMosaicSTFResponseSequences;
visualizeSamplingPositionsForUncroppedMosaic = options.visualizeSamplingPositionsForUncroppedMosaic;
visualizeSpatialRelationshipToSourceMosaic = options.visualizeSpatialRelationshipToSourceMosaic;

% Stage 3B visualizations (surround pooling function derivation)
visualizeFullAndMaximalExcursionSTF = options.visualizeFullAndMaximalExcursionSTF;
visualizeGaussianFitToCenterSTF = options.visualizeGaussianFitToCenterSTF;

% Stage 3B inspection visualization
summaryInsteadOfSeparateInspectionFigures = options.summaryInsteadOfSeparateInspectionFigures;

% Stage 3C visualizations
visualizeOptimizationGridOnTopOfMosaic = options.visualizeOptimizationGridOnTopOfMosaic;
visualizeSurroundConeWeightsInterpolationProcess = options.visualizeSurroundConeWeightsInterpolationProcess;

% Close previously open figures
closePreviouslyOpenFigures = options.closeOpenFigures;

if (closePreviouslyOpenFigures)
    % Close any stray figs
    close all;
end

% Start the AppleSiliconeParPoolManager
ASPPManager = AppleSiliconParPoolManager(options.AppleSiliconParPoolSize);


% Generate the necessary mosaic params struct
pStruct = RGCMosaicConstructor.helper.utils.initializeRGCMosaicGenerationParameters(...
    coneMosaicSpecies, opticsSubjectName, rgcMosaicName, targetVisualSTFdescriptor);


% Generate spatial grid covering the extent of the synthesized mRGC.
% Surround pooling functions will be derived at each node (position) of this grid
optimizationPositionsAndSizesGrids = RGCMosaicConstructor.compute.surroundOptimizationGrid(...
    pStruct.rgcMosaicSurroundOptimization.peripheralOptimizationSamplingScheme, ...
    pStruct.rgcMosaicSurroundOptimization.minGridSize, ...
    pStruct.rgcMosaicSurroundOptimization.maxGridSize, ...
    pStruct.whichZernikeDataBase, pStruct.whichEye, pStruct.sourceLatticeSizeDegs, ...
    pStruct.rgcMosaicSurroundOptimization.mosaicEccDegs, ...
    pStruct.rgcMosaicSurroundOptimization.mosaicSizeDegs, ...
    'withExtremePositions', pStruct.rgcMosaicSurroundOptimization.addEightExtremePositions,...
    'visualizeOptimizationGrid', onlyVisualizeOptimizationGrid, ...
    'exportVisualizationPDF', true, ...
    'exportVisualizationPNG', true);

if (options.onlyVisualizeOptimizationGrid)
    return;
end

if (~isempty(computeSelectOptimizationPositionIndices))
    optimizationPositionIndicesToCompute = computeSelectOptimizationPositionIndices;
else
    % Compute surround optimization functions for all grid positions
    switch (positionSetToCompute)
        case 'full'
            optimizationPositionIndicesToCompute = 1:size(optimizationPositionsAndSizesGrids,1);
        case 'even'
            optimizationPositionIndicesToCompute = 1:2:size(optimizationPositionsAndSizesGrids,1);
        case 'odd'
            optimizationPositionIndicesToCompute = 2:2:size(optimizationPositionsAndSizesGrids,1);
        case '1/3'
            optimizationPositionIndicesToCompute = 1:3:size(optimizationPositionsAndSizesGrids,1);
        case '2/3'
            optimizationPositionIndicesToCompute = 2:3:size(optimizationPositionsAndSizesGrids,1);
        case '3/3'
            optimizationPositionIndicesToCompute = 3:3:size(optimizationPositionsAndSizesGrids,1);
        case '1/4'
            optimizationPositionIndicesToCompute = 1:4:size(optimizationPositionsAndSizesGrids,1);
        case '2/4'
            optimizationPositionIndicesToCompute = 2:4:size(optimizationPositionsAndSizesGrids,1);
        case '3/4'
            optimizationPositionIndicesToCompute = 3:4:size(optimizationPositionsAndSizesGrids,1);
        case '4/4'
            optimizationPositionIndicesToCompute = 4:4:size(optimizationPositionsAndSizesGrids,1);
        otherwise
            error('Unknown positionSetToCompute: ''%s''.', positionSetToCompute);
    end % switch
end



% Generate the surroundRetinalConePoolingModel params struct
surroundRetinalConePoolingModelParamsStruct = ...
    RGCMosaicConstructor.helper.surroundPoolingOptimizerEngine.generateSurroundRetinalConePoolingStruct(...
    pStruct.rgcMosaicSurroundOptimization.optimizationStrategy);


% Generate targetVisualSTFmodifierStruct
targetVisualSTFmodifierStruct = RGCMosaicConstructor.helper.surroundPoolingOptimizerEngine.generateTargetVisualSTFmodifiersStruct(...
    pStruct.rgcMosaicSurroundOptimization.targetVisualSTFdescriptor);


% Generate the surroundConnectivity simulation params struct
surroundConnectivitySimulationParamsStruct = RGCMosaicConstructor.helper.surroundPoolingOptimizerEngine.generateSurroundConnectivitySimulationParamsStruct(...
    pStruct.whichZernikeDataBase, pStruct.whichSubjectID, pStruct.rgcMosaic.employRFCenterOverlappingMosaic, ...
    optimizationPositionsAndSizesGrids, surroundRetinalConePoolingModelParamsStruct, ...
    targetVisualSTFmodifierStruct);


if (onlyVisualizeOpticsAtOptimizationGrid)
    % Generate and visualize the optics at the optimization grid nodes
    [~, ~, ~, theOptimizationNodePSFs, theOptimizationNodeCroppedMosaics] = RGCMosaicConstructor.compute.poolingFunctionsForSurroundOptimizationGrid(...
        pStruct.whichEye, ...
        pStruct.rgcMosaicSurroundOptimization.mosaicEccDegs, ...
        pStruct.rgcMosaicSurroundOptimization.mosaicSizeDegs, ...
        pStruct.rgcMosaic.spatialChromaticUniformityTradeoff, ...
        pStruct.customLMSconeDensities, ...
        surroundConnectivitySimulationParamsStruct, ...
        'onlyVisualizeOpticsAtOptimizationGrid', true);

    RGCMosaicConstructor.visualize.opticsAtOptimizationPositions(...
        theOptimizationNodePSFs, theOptimizationNodeCroppedMosaics, ...
        surroundConnectivitySimulationParamsStruct.optimizationPositionsGrid, ...
        surroundConnectivitySimulationParamsStruct.optimizationSizeGrid, ...
        pStruct.rgcMosaicSurroundOptimization.mosaicEccDegs, ...
        pStruct.rgcMosaicSurroundOptimization.mosaicSizeDegs, ...
        rgcMosaicSizeCoVisualizedWithOpticsAtOptimizationPositions, ...
        pStruct.whichZernikeDataBase, ...
        pStruct.whichSubjectID, ...
        pStruct.whichEye);
    return;
end

if (regenerateMosaicAtStage3A)
    % Compute input cone mosaic STF responses

    RGCMosaicConstructor.compute.poolingFunctionsForSurroundOptimizationGrid(...
        pStruct.whichEye, ...
        pStruct.rgcMosaicSurroundOptimization.mosaicEccDegs, ...
        pStruct.rgcMosaicSurroundOptimization.mosaicSizeDegs, ...
        pStruct.rgcMosaic.spatialChromaticUniformityTradeoff, ...
        pStruct.customLMSconeDensities, ...
        surroundConnectivitySimulationParamsStruct, ...
        'optimizationPositionIndicesToCompute', optimizationPositionIndicesToCompute, ...
        'computeInputConeMosaicResponses', true, ...
        'optimizeSurroundConePooling', false, ...
        'visualizeEmployedPSF', visualizeEmployedPSF, ...
        'visualizeStrehlRatioOptimization', visualizeStrehlRatioOptimization, ...
        'visualizeInputConeMosaicSTFResponseSequences', visualizeInputConeMosaicSTFResponseSequences, ...
        'visualizeSamplingPositionsForUncroppedMosaic', visualizeSamplingPositionsForUncroppedMosaic, ...
        'visualizeSpatialRelationshipToSourceMosaic', visualizeSpatialRelationshipToSourceMosaic);
    return;
end  % regenerateMosaicAtStage3A



if (regenerateMosaicAtStage3B) || (inspectMosaicAtStage3B)

    if (regenerateMosaicAtStage3B)
        % Optimize all numerosities
        centerConeNumerositiesToOptimize = [];
    end

    % User may select to use params from a fixed H1 cell index
    if (strcmp(surroundRetinalConePoolingModelParamsStruct.name, 'PackerDacey2002H1FixedCellIndex'))
        % Query user regarding the H1 cell index to employ
        [fixedH1CellIndex, inspectedOptimizationResultsTargetRFcenterConesNum, ...
            inspectedOptimizationResultsTargetRFcenterDominantConeType, ...
            theOptimizationResultsFileNameToBeInspected] = RGCMosaicConstructor.helper.queryUserFor.fixedH1CellIndex(...
            (guiSelectedSingleOptimizationResult&&performIspectOptimizationResultsAction), pStruct.rgcMosaic.employRFCenterOverlappingMosaic);

        % Add to the surroundRetinalConePoolingModelParamsStruct the fixed H1 cell index to be used
        surroundRetinalConePoolingModelParamsStruct.fixedH1CellIndex = fixedH1CellIndex;
    end

    if (inspectMosaicAtStage3B)

        % Empty [] numerosity will inspect surround pooling functions for
        % all numerosities encountered in the synthesized RGCMosaic patch
        inspectedOptimizationResultsTargetRFcenterConesNum = centerConeNumerosityToInspect;

        % Center cone dominance
        inspectedOptimizationResultsTargetRFcenterDominantConeType = centerConeDominanceToInspect;

        % Get all the surround pooling optimization file names
        [theOptimizationResultsFileNameCollectionToBeInspected, theOptimizationResultsTargetCenterConesNumToBeInspected] = ...
            RGCMosaicConstructor.compute.poolingFunctionsForSurroundOptimizationGrid(...
            pStruct.whichEye,  ...
            pStruct.rgcMosaicSurroundOptimization.mosaicEccDegs, ...
            pStruct.rgcMosaicSurroundOptimization.mosaicSizeDegs, ...
            pStruct.rgcMosaic.spatialChromaticUniformityTradeoff, ...
            pStruct.customLMSconeDensities, ...
            surroundConnectivitySimulationParamsStruct, ...
            'optimizationPositionIndicesToCompute', optimizationPositionIndicesToCompute, ...
            'centerConeNumerositiesToOptimize', inspectedOptimizationResultsTargetRFcenterConesNum, ...
            'centerConeDominanceToOptimize', inspectedOptimizationResultsTargetRFcenterDominantConeType, ...
            'computeInputConeMosaicResponses', ~true, ...
            'optimizeSurroundConePooling', ~true, ...
            'onlyReturnSurroundOptimizationResultFilenames', true);

        % Go through each optimization file and plot a summary of the optimization results
        for iOptimizationResultsFileIndex = 1:numel(theOptimizationResultsFileNameCollectionToBeInspected)

            theOptimizationResultsFileNameToBeInspected = theOptimizationResultsFileNameCollectionToBeInspected{iOptimizationResultsFileIndex};

            % See if the file exists
            dataAvailable = false;
            try
                load(theOptimizationResultsFileNameToBeInspected, ...
                    'theMRGCMosaic', ...
                    'targetVisualSTFparams', ...
                    'theTargetRGCindex', ...
                    'optimizationResults');
                dataAvailable = true;
            catch
                fprintf(2,'\nThe optimization results file \n\t %s \n was **NOT** found. Skipping inspection.\n', theOptimizationResultsFileNameToBeInspected);
                pause(1)
                continue
            end

            % Specify visualization parameters
            % Use fixed spatial support and scale bar when plotting the cone weights maps and line weighting functions
            % If [] is specified, these are computed automatically
            if (sqrt(sum(pStruct.rgcMosaicSurroundOptimization.mosaicEccDegs.^2,2)) > 20)
                fixedSpatialSupportTickSeparationArcMinForConePoolingMaps =  60;

                % Match the Field 2010 paper scale bar in Fig. 4 which was 25 microns
                Field2010Figure4CellsScaleBarMicrons = 25;

                % Convert to degs in macaque retina
                Field2010Figure4CellsScaleBarDegs = RGCMosaicConstructor.helper.convert.eccentricityInMacaqueRetina('MMsToDegs', Field2010Figure4CellsScaleBarMicrons * 1e-3);

                % Convert to degs in human retina
                fixedScaleBarDegsForConePoolingMaps = RGCMosaicConstructor.helper.convert.eccentricityDegsBetweenSpecies('MacaqueRetinaToHumanRetina', Field2010Figure4CellsScaleBarDegs);

            elseif (sqrt(sum(pStruct.rgcMosaicSurroundOptimization.mosaicEccDegs.^2,2)) < 1)
                % For foveal mosaics, 2.4 arc min which is 0.04 degs
                fixedSpatialSupportTickSeparationArcMinForConePoolingMaps =  2.4;
                fixedScaleBarDegsForConePoolingMaps =  0.05;

            else
                % 6 arc min which is 0.1 degs
                fixedSpatialSupportTickSeparationArcMinForConePoolingMaps =  6;
                fixedScaleBarDegsForConePoolingMaps =  0.1;
            end

            [pdfExportSubDir, theSummaryPDFfileName] = RGCMosaicConstructor.filepathFor.optimizationResultsSummaryPDF(...
                theOptimizationResultsFileNameToBeInspected, ...
                'generateMissingSubDirs', true);

            % Visualize imported optimization results and export PDFs of the analyses
            RGCMosaicConstructor.visualize.optimizationResults(optimizationResults, ...
                theMRGCMosaic, theTargetRGCindex, targetVisualSTFparams, ...
                pdfExportSubDir, ...
                theOptimizationResultsTargetCenterConesNumToBeInspected(iOptimizationResultsFileIndex), ...
                inspectedOptimizationResultsTargetRFcenterDominantConeType, ...
                summaryInsteadOfSeparateInspectionFigures, theSummaryPDFfileName, ...
                'fixedSpatialSupportTickSeparationArcMin', fixedSpatialSupportTickSeparationArcMinForConePoolingMaps, ...
                'fixedScalaBarDegs', fixedScaleBarDegsForConePoolingMaps, ...
                'contourGenerationMethod', 'ellipseFitToPooledConePositions', ...
                'maxNumberOfConesOutsideContour', 0);

        end % for iOptimizationResultsFileIndex
        return;
    end % if (inspectMosaicAtStage3B)

    if (regenerateMosaicAtStage3B)
        % The default initial values
        defaultInitialValuesForSurroundPoolingModel = struct(...
            'poolingModel', struct(...
            'name', surroundConnectivitySimulationParamsStruct.poolingOptimizationParamsStruct.poolingModel.name, ...
            'weightsComputeHandle', surroundConnectivitySimulationParamsStruct.poolingOptimizationParamsStruct.poolingModel.weightsComputeHandle), ...
            'optimizedValues', struct(...
            'Kc', 1, ...
            'RwDegs', 0.258, ...
            'KsKcRatio', 0.723, ...
            'VnVwRatio', 0.175, ...
            'RnRwRatio', 0.227) ...
            );

        switch (initialSurroundOptimizationValuesSource)
            case {'imported exact match', 'imported closest match'}
                userSuppliedInitialValuesForSurroundPoolingModel = defaultInitialValuesForSurroundPoolingModel;

                % Try to load optimizationResults from a previously generated optimizationResults file
                optimizationResults = ...
                    RGCMosaicConstructor.helper.surroundPoolingOptimizerEngine.findPreviouslyOptimizedSurroundPoolingModels(...
                    pStruct.whichEye,  ...
                    pStruct.rgcMosaicSurroundOptimization.mosaicEccDegs, ...
                    pStruct.rgcMosaicSurroundOptimization.mosaicSizeDegs, ...
                    pStruct.rgcMosaic.spatialChromaticUniformityTradeoff, ...
                    pStruct.customLMSconeDensities, ...
                    surroundConnectivitySimulationParamsStruct, ...
                    'targetRFcenterConesNum', centerConeNumerositiesToOptimize, ...
                    'targetRFcenterDominantConeType', centerConeDominanceToOptimize, ...
                    'initialSurroundOptimizationValuesSource', initialSurroundOptimizationValuesSource, ...
                    'optimizationPositionIndicesToCompute', optimizationPositionIndicesToCompute);
                if (~isempty(optimizationResults))
                    % Extract optimizedValues from the loaded optimizationResults
                    userSuppliedInitialValuesForSurroundPoolingModel.optimizedValues = ...
                        RGCMosaicConstructor.helper.surroundPoolingOptimizerEngine.extractPreviouslyOptimizedValues(optimizationResults);
                end
                % Try to load an exact optimizationResults file at runtime
                userSuppliedInitialValuesForSurroundPoolingModel.attemptToLoadExactOptimizationResultsFile = true;
                userSuppliedInitialValuesForSurroundPoolingModel.skipOptimizationIfOptimizationFileExists = false;

            case 'skip if previous file exists'
                userSuppliedInitialValuesForSurroundPoolingModel = defaultInitialValuesForSurroundPoolingModel;

                % Try to load optimizationResults from a previously generated optimizationResults file
                optimizationResults = ...
                    RGCMosaicConstructor.helper.surroundPoolingOptimizerEngine.findPreviouslyOptimizedSurroundPoolingModels(...
                    pStruct.whichEye,  ...
                    pStruct.rgcMosaicSurroundOptimization.mosaicEccDegs, ...
                    pStruct.rgcMosaicSurroundOptimization.mosaicSizeDegs, ...
                    pStruct.rgcMosaic.spatialChromaticUniformityTradeoff, ...
                    pStruct.customLMSconeDensities, ...
                    surroundConnectivitySimulationParamsStruct, ...
                    'targetRFcenterConesNum', centerConeNumerositiesToOptimize, ...
                    'targetRFcenterDominantConeType', centerConeDominanceToOptimize, ...
                    'initialSurroundOptimizationValuesSource', 'imported exact match', ...
                    'optimizationPositionIndicesToCompute', optimizationPositionIndicesToCompute);
                if (~isempty(optimizationResults))
                    % Extract optimizedValues from the loaded optimizationResults
                    userSuppliedInitialValuesForSurroundPoolingModel.optimizedValues = ...
                        RGCMosaicConstructor.helper.surroundPoolingOptimizerEngine.extractPreviouslyOptimizedValues(optimizationResults);
                end

                % Try to load an exact optimizationResults file at runtime
                userSuppliedInitialValuesForSurroundPoolingModel.attemptToLoadExactOptimizationResultsFile = true;
                userSuppliedInitialValuesForSurroundPoolingModel.skipOptimizationIfOptimizationFileExists = true;

            case 'default'
                % Generate userSuppliedInitialValuesForSurroundPoolingModel from scratch
                userSuppliedInitialValuesForSurroundPoolingModel = defaultInitialValuesForSurroundPoolingModel;
                userSuppliedInitialValuesForSurroundPoolingModel.skipOptimizationIfOptimizationFileExists = false;

            case 'none'
                userSuppliedInitialValuesForSurroundPoolingModel = [];

            otherwise
                error('Unknown initialSurroundOptimizationValuesSource: ''%s''.\n', initialSurroundOptimizationValuesSource);
        end % switch (initialSurroundOptimizationValuesSource)

        % Optimize surround pooling weights !
        RGCMosaicConstructor.compute.poolingFunctionsForSurroundOptimizationGrid(...
            pStruct.whichEye,  ...
            pStruct.rgcMosaicSurroundOptimization.mosaicEccDegs, ...
            pStruct.rgcMosaicSurroundOptimization.mosaicSizeDegs, ...
            pStruct.rgcMosaic.spatialChromaticUniformityTradeoff, ...
            pStruct.customLMSconeDensities, ...
            surroundConnectivitySimulationParamsStruct, ...
            'optimizationPositionIndicesToCompute', optimizationPositionIndicesToCompute, ...
            'centerConeNumerositiesToOptimize', centerConeNumerositiesToOptimize, ...
            'centerConeDominanceToOptimize',centerConeDominanceToOptimize, ...
            'computeInputConeMosaicResponses', ~true, ...
            'optimizeSurroundConePooling', true, ...
            'doNotWorryAboutMaximizingTargetRFcenterLMconeRatio', pStruct.rgcMosaicSurroundOptimization.employLconeDominanceOptimizationOnly, ...
            'userSuppliedInitialValuesForModelVariables', userSuppliedInitialValuesForSurroundPoolingModel, ...
            'visualizeFullAndMaximalExcursionSTF', visualizeFullAndMaximalExcursionSTF, ...
            'visualizeGaussianFitToCenterSTF', visualizeGaussianFitToCenterSTF, ...
            'onlyReturnSurroundOptimizationResultFilenames', false);

        return;
    end % if (regenerateMosaicAtStage3B)

end %if (regenerateMosaicAtStage3B) || (inspectMosaicAtStage3B)

if (inspectSurroundPoolingInterpolationGrid)
    hFig = RGCMosaicConstructor.compute.computeReadyMosaic(...
        pStruct.whichEye, ...
        pStruct.rgcMosaicSurroundOptimization.mosaicEccDegs, ...
        pStruct.rgcMosaicSurroundOptimization.mosaicSizeDegs, ...
        pStruct.rgcMosaic.spatialChromaticUniformityTradeoff, ...
        pStruct.customLMSconeDensities, ...
        surroundConnectivitySimulationParamsStruct, ...
        optimizationPositionIndicesToCompute, ...
        true, ...
        'onlyVisualizeOptimizationGrid', true, ...
        'employLconeDominanceOptimizationOnly', pStruct.rgcMosaicSurroundOptimization.employLconeDominanceOptimizationOnly);
    return;
end

if (regenerateMosaicAtStage3C)
    % Default additional variance is zero
    surroundVarianceInComputeReadyMosaic = struct();

    % Or introduce additional variance and a bias
    if ( (~isempty(pStruct.rgcMosaicSurroundOptimization.intSensRatioBias)) && ...
            (~isempty(pStruct.rgcMosaicSurroundOptimization.intSensRatioVariance)) )
        surroundVarianceInComputeReadyMosaic = struct(...
            'intSensRatioBias', pStruct.rgcMosaicSurroundOptimization.intSensRatioBias, ...
            'intSensRatioSigma', sqrt(pStruct.rgcMosaicSurroundOptimization.intSensRatioVariance));
    end


    hFig = RGCMosaicConstructor.compute.computeReadyMosaic(...
        pStruct.whichEye, ...
        pStruct.rgcMosaicSurroundOptimization.mosaicEccDegs, ...
        pStruct.rgcMosaicSurroundOptimization.mosaicSizeDegs, ...
        pStruct.rgcMosaic.spatialChromaticUniformityTradeoff, ...
        pStruct.customLMSconeDensities, ...
        surroundConnectivitySimulationParamsStruct, ...
        optimizationPositionIndicesToCompute, ...
        visualizeOptimizationGridOnTopOfMosaic, ...
        'employLconeDominanceOptimizationOnly', pStruct.rgcMosaicSurroundOptimization.employLconeDominanceOptimizationOnly, ...
        'surroundVarianceInComputeReadyMosaic', surroundVarianceInComputeReadyMosaic, ...
        'visualizeInterpolationProcess', visualizeSurroundConeWeightsInterpolationProcess);

    return;
end % if (regenerateMosaicAtStage3C)


if (visualizeCenterSurroundConePoolingMapsOfSynthesizedCells)

    % Extract mosaic and optics params for the original prebaked mosaic
    [mosaicParams, opticsParams] = RGCMosaicConstructor.helper.utils.extractSynthesizedMosaicAndOpticsParams(...
        pStruct, targetVisualSTFdescriptor);

    % Load the synthesized mRGCmosaic and generated the optics for the computation
    [theMRGCmosaic, ~, thePSF] = mRGCMosaic.loadPrebakedMosaic(mosaicParams, opticsParams);

    % Plot the cone pooling RF map of the exemplar mRGC
    figNo = 1000; figPos = [1000 500];

    % Tick separation in arc min
    spatialSupportTickSeparationArcMin = 18;

    % Add a scale bar, 0.15 degs in size
    scaleBarDegs = 0.15;

    % Include surround cones whose pooling weights are >= 0.001
    minSurroundConeWeight = 0.001;

    % Back to default visualized cone weights
    minCenterConeWeight = mRGCMosaic.sensitivityAtPointOfOverlap;

    % Visualize the mRGC mosaic and its entire input cone mosaic,
    % identifying the location of one exemplar mRGC
    % The index of the exemplar mRGC
    theTargetRGCindex = 10;

    % Subdirectory for exporting the generated PDFs
    exportVisualizationPDFdirectory = 'mosaicComponentPDFs';

    % Plot the cone pooling RF map of the exemplar mRGC along with
    % line weighting functions of the center and of the surround cone pooling weights
    % along the horizontal and vertical axes
    theMRGCmosaic.visualizeCenterSurroundConePoolingMap(theTargetRGCindex, ...
        'minConeWeightForVisualizingRFcenterPooling', minCenterConeWeight, ...
        'minConeWeightForVisualizingRFsurroundPooling', minSurroundConeWeight, ...
        'minSurroundConeWeightRelativity', 'center', ...
        'spatialSupportTickSeparationArcMin', spatialSupportTickSeparationArcMin, ...
        'withLineWeightingFunctions', true, ...
        'scaleBarDegs', scaleBarDegs, ...
        'doNotLabelScaleBar', true, ...
        'plotTitle', sprintf('scale bar: %2.2f degs', scaleBarDegs), ...
        'figNo', figNo+1, ...
        'figPos', figPos, ...
        'exportToFigurePDFsDirWithPDFFileName', sprintf('RFmap%dWithLineWeightingFunctions.pdf', theTargetRGCindex), ...
        'pdfExportSubDir', exportVisualizationPDFdirectory);
end


end
