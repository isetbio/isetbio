function run = isetbioTutorialTest(varargin)
% Run ISETBio tutorials through the shared ISETCam test engine.
%
% Syntax:
%   run = isetbioTutorialTest
%   run = isetbioTutorialTest('selection',scriptName)
%   run = isetbioTutorialTest('start',scriptName)
%   run = isetbioTutorialTest('mode','full')
%   run = isetbioTutorialTest('mode','full','start',scriptName)
%   run = isetbioTutorialTest('visible',true)
%
% With no arguments, all tutorials run in core mode. 'selection' runs only
% scriptName; 'start' runs scriptName and every tutorial after it.
%
% 'mode' is 'core' (default) or 'full', and may be combined with
% 'selection' or 'start'. A script whose source has the comment marker
% '% SkipUnlessFull' is skipped in core mode and run in full mode. It is
% also run when named with 'selection'. A script marked '% SkipFile', or
% under an excluded directory, is skipped in every mode.
%
% 'visible' is true or false, and may be combined with any other option.
% When false, the scripts run in a second MATLAB process started with
% -noFigureWindows, so no figure or app window appears and the run does
% not take the keyboard focus. Its output is shown here and the run record
% is returned as usual. When true, the scripts run in this session and
% their figures appear. The default is true with 'selection', so that
% checking one script shows its figures, and false otherwise.
%
% The options are parsed by ieRunTutorialExampleTests.

repoRoot = isetbioRootPath;
localEnsureISETCam(repoRoot);

config = struct();
config.repositoryName = 'ISETBio';
config.repositoryRoot = repoRoot;
config.suiteKind = 'tutorials';
config.runnerName = mfilename;
config.skipPathPatterns = { ...
    [filesep 'data' filesep], ...
    'underDevelopment', ...
    ['hyperspectral' filesep 'support']};

run = ieRunTutorialExampleTests(config,varargin{:});

end

function localEnsureISETCam(repoRoot)
%% Add the sibling ISETCam dependency when the shared engine is unavailable.

if ~isempty(which('ieRunTutorialExampleTests')), return; end
dependencyRoot = fullfile(fileparts(repoRoot),'isetcam');
if ~isfolder(dependencyRoot)
    error('isetbioTutorialTest:MissingISETCam', ...
        'ISETCam dependency not found: %s',dependencyRoot);
end
addpath(genpath(dependencyRoot));

end
