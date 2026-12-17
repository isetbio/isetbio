function [decodedFileName,coneMosaicSpecies, opticsSubjectName, rgcMosaicName, targetVisualSTFdescriptor] = ...
    descriptorsFromMRGCMosaicFilename(mosaicFilename, candidateDescriptors)
% Decode the descriptors of an mRGCMosaic from its filename
%
% Syntax
%   [decodedFileName,coneMosaicSpecies, opticsSubjectName, rgcMosaicName, targetVisualSTFdescriptor] = ...
%           mRGCMosaic.descriptorsFromMRGCMosaicFilename(mosaicFilename, candidateDescriptors)
%
% Returns
%   decodedFileName             - True if sucessful, false otherwise
%   coneMosaicSpecies           - The coneMosaicSpecies descriptor
%   opticsSubjectName           - The opticsSubjectName descriptor 
%   rgcMosaicName               - The rgcMosaicName descriptor 
%   targetVisualSTFdescriptor   - The targetVisualSTFdescriptor descriptor
%
% Description
%   Method to extract the mosaic descriptors 
%  (coneMosaicSpecies, opticsSubjectName, rgcMosaicName, targetVisualSTFdescriptor)
%  from its filename. These descriptors are used in
%  mRGCMosaic.loadPrebakedMosaic(). The user must provide the candidateDescriptors
%  as a struct with the following cell arrays as fields:
%     - coneMosaicSpecies = {'human','macaque'};
%     - opticsSubjectName = {'JCNpaperDefaultSubject' ...
%     - rgcMosaicName = {'VSS2024TalkTemporal3DegsMosaic' ...
%     - targetVisualSTFdescriptor = {'default' ...
%
%  See t_inspectAllPrebakedMosaics() for examples of these fields
%
% See also
%   sdrPrebakedCircuitFile, mRGCMosaic.listPrebakedMosaics,
%   sdrLegacyFilenameMap

decodedFileName = false;
coneMosaicSpecies = [];
opticsSubjectName = [];
rgcMosaicName = [];
targetVisualSTFdescriptor = [];

for iSpecies = 1:numel(candidateDescriptors.coneMosaicSpecies)
    theSpecies = candidateDescriptors.coneMosaicSpecies{iSpecies};
    for iOpticsSubj = 1:numel(candidateDescriptors.opticsSubjectName)
        theOpticsSubjectName = candidateDescriptors.opticsSubjectName{iOpticsSubj};
        for iMosaicName = 1:numel(candidateDescriptors.rgcMosaicName)
            theMosaicName = candidateDescriptors.rgcMosaicName{iMosaicName};
            for iSTFdescriptor = 1:numel(candidateDescriptors.targetVisualSTFdescriptor)
                theSTFdescriptor = candidateDescriptors.targetVisualSTFdescriptor{iSTFdescriptor};

                try
                    [~, ~, ~, ~, theName] = mRGCMosaic.loadPrebakedMosaic(...
                        theSpecies, theOpticsSubjectName, theMosaicName, theSTFdescriptor, ...
                        'onlyReturnMosaicFilename', true);
                catch err
                    continue
                end

                if (strcmp(mosaicFilename, theName))
                    decodedFileName = true;
                    coneMosaicSpecies = theSpecies;
                    opticsSubjectName = theOpticsSubjectName;
                    rgcMosaicName = theMosaicName;
                    targetVisualSTFdescriptor = theSTFdescriptor;
                end

                if (decodedFileName); continue; end
            end % for iSTFdescriptor

            if (decodedFileName); continue; end
        end % for iMosaicName

        if (decodedFileName); continue; end
    end % iOpticsSubj

    if (decodedFileName); continue; end
end % iSpecies
end

