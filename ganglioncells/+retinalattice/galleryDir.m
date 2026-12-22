function theGalleryDir = galleryDir(neuronType)
% Return the local lattice gallery directory, creating it if needed
%
% Syntax
%   theGalleryDir = retinalattice.galleryDir(neuronType)
%
% Description
%   The lattice gallery is where retinalattice.generatePatch writes a
%   locally generated lattice and its *_progress.mat history, and where
%   retinalattice.import.sourceLatticeFile looks first for a lattice.
%
%   The gallery lives under isetbio/local, which Git ignores:
%      local/lattices/cones  for 'cones'
%      local/lattices/rgc    for 'midget ganglion cells' and 'ipRGCs'
%
% Inputs
%   neuronType - 'cones', 'midget ganglion cells', or 'ipRGCs'
%
% Returns
%   theGalleryDir - Full path to the gallery directory
%
% See also
%   retinalattice.configure, retinalattice.listPrecomputedPatches,
%   retinalattice.import.sourceLatticeFile

% History:
%   12/22/26  dhb  Wrote it. The gallery used to be in the repository's data
%                  tree (data/datafiles/cones/lattices and
%                  data/datafiles/rgc/lattices). Files generated there showed
%                  up as untracked files in the repository, which can block
%                  a pull. Moved to local so that generated files stay out
%                  of the tracked tree.

switch (neuronType)
    case 'cones'
        theSubDir = 'cones';
    case {'midget ganglion cells', 'ipRGCs'}
        theSubDir = 'rgc';
    otherwise
        error('galleryDir:UnknownNeuronType', ...
            'Unknown neuron type: ''%s''.', neuronType);
end

theGalleryDir = fullfile(isetbioRootPath, 'local', 'lattices', theSubDir);
if ~isfolder(theGalleryDir)
    mkdir(theGalleryDir);
end

end
