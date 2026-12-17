function tests = test_isetbioValidationRunners()
tests = functiontests(localfunctions);
end

function testPublicRunnerLocations(testCase)
%% Public validation entry points live together in validate.

validateDir = fileparts(fileparts(mfilename('fullpath')));
runnerNames = {'isetbioUnitTest','isetbioTutorialTest','isetbioSampleTest'};
for runnerIndex = 1:numel(runnerNames)
    runnerPath = which(runnerNames{runnerIndex});
    verifyEqual(testCase,fileparts(runnerPath),validateDir);
end

end

function testTutorialOptionNames(testCase)
%% Removed option aliases fail before a tutorial run begins.

verifyError(testCase,@() isetbioTutorialTest('select','t_missing'), ...
    'isetbioTutorialTest:InvalidOption');
verifyError(testCase,@() isetbioTutorialTest('t_missing'), ...
    'isetbioTutorialTest:InvalidInput');
verifyError(testCase,@() isetbioTutorialTest('mode','fast'), ...
    'isetbioTutorialTest:InvalidMode');
verifyError(testCase,@() isetbioTutorialTest('selection','t_missing','start','t_missing'), ...
    'isetbioTutorialTest:InvalidInput');

end

function testSampleOptionNames(testCase)
%% Removed option aliases fail before a sample run begins.

verifyError(testCase,@() isetbioSampleTest('select','s_missing'), ...
    'isetbioSampleTest:InvalidOption');
verifyError(testCase,@() isetbioSampleTest('s_missing'), ...
    'isetbioSampleTest:InvalidInput');
verifyError(testCase,@() isetbioSampleTest('mode','fast'), ...
    'isetbioSampleTest:InvalidMode');
verifyError(testCase,@() isetbioSampleTest('selection','s_missing','start','s_missing'), ...
    'isetbioSampleTest:InvalidInput');

end
