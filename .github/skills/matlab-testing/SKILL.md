---
name: matlab-testing
description: Develop, run, diagnose, or report ISETBio MATLAB tests. Use when changing production MATLAB code, adding function-based tests or local _tests_ runners, running isetbioUnitTest, isetbioTutorialTest, or isetbioSampleTest, investigating SkipFile behavior, checkpoints, or ieTestReport output.
---

# ISETBio MATLAB Testing

## Instructions & Guidelines

### Choose the Smallest Relevant Check

ISETBio uses ISETCam's shared test engine and reporting tools. Begin with the
nearest subsystem runner, then run directly related tutorial or sample smoke
tests, and run the repository core suite before sharing a substantial change.

```matlab
results = isetbioUnitTest;          % core unit suite
results = isetbioUnitTest('full');  % includes FullOnly tests

results = conesUnitTest;            % focused subsystem examples
results = eyemovementUnitTest;
results = opticalimageUnitTest;
```

Run all teaching scripts only for broad changes:

```matlab
tutorialRun = isetbioTutorialTest;
sampleRun = isetbioSampleTest;
```

Run one script with `selection`, or resume from a named script with `start`:

```matlab
run = isetbioTutorialTest('selection','t_cMosaicBasic');
run = isetbioSampleTest('selection','s_matlabConv2');
run = isetbioTutorialTest('start','t_cMosaicBasic');
```

### Test Authoring

- Place tests with the subsystem or behavior they protect, in a colocated
  `_tests_` directory.
- Name function-based test files `test_<subject>.m` and begin them with
  `tests = functiontests(localfunctions)`.
- Test accessors, computations, dimensions/shapes, invariants, validation
  errors, and stable golden values using explicit named tolerances.
- Keep core tests deterministic and non-interactive. Control randomness and
  classify GUI, smoke, slow, or resource-heavy cases outside the core suite.
- Provide each `_tests_` directory a local `<area>UnitTest.m` runner based on
  `TestSuite.fromFolder`, `TestRunner.withTextOutput`, and `ieTestReport`.
  Default to `core` and accept `full` for all cases.
- Runners must close figures created by the test run while preserving figures
  that existed before it started.
- Do not duplicate an ISETCam test when ISETCam already owns the behavior.
  Migrate legacy `isetvalidate` checks to the subsystem they protect.

### Script Runs, Skips, and Reports

Tutorial and sample runners discover `t_*` and `s_*` files. To deliberately
discover but skip a resource-dependent or interactive script, add this exact
comment anywhere in the file:

```matlab
% SkipFile
```

Use it sparingly and remove it when routine execution becomes practical. The
legacy `% UTTBSkip` marker remains compatible but new work uses `% SkipFile`.

A script that works but is too heavy for routine runs carries this marker
instead:

```matlab
% SkipUnlessFull
```

The runners skip it in core mode, the default, and run it in full mode.
`'mode'` can be combined with `'selection'` or `'start'`:

```matlab
tutorialRun = isetbioTutorialTest('mode','full');
run = isetbioTutorialTest('mode','full','start','t_cMosaicBasic');
```

Naming a marked script with `'selection'` runs it without `'mode','full'`.
`% SkipFile` is not overridden by `'selection'` or by full mode. Scripts
under `data/`, `underDevelopment`, `development`, or `library` are excluded
by path and are never run by the runners, whatever their marker or the mode.
The mRGC tutorials are the current `% SkipUnlessFull` scripts. The mode and
marker are implemented in ISETCam's `ieRunTutorialSampleTests`.

A whole-suite or `'start'` run executes the scripts in a second MATLAB
process started with `-noFigureWindows`, so no figure or ISET app window
appears and the run does not take the keyboard focus. The output is shown in
your session and the run record is returned as usual. A `'selection'` run
executes the script in your own session with its figures showing. Pass
`'visible'` to override either default:

```matlab
run = isetbioTutorialTest('visible',true);   % whole suite, figures showing
run = isetbioTutorialTest('selection','t_cMosaicBasic','visible',false);
```

An agent or other unattended job that runs a script with `'selection'`
should pass `'visible',false`, so that no windows open on the user's screen.

Runs save `checkpoint.mat`, `progress.log`, and `planned-files.txt` below a
timestamped directory in `local/`. Report a completed or interrupted run with:

```matlab
ieTestReport(run,'List',{'failed','skipped'});
ieTestReport('/path/to/run/directory','List','all');
```

When a sandboxed MATLAB batch run silently fails or exits with status 1,
retry with permission to write MATLAB preferences or caches outside the repo.

### Continuous Integration and Paired ISETCam Branches

`.github/workflows/ci.yml` runs the tests in `validate/_tests_` on every
pull request and on pushes to `main`, against a checkout of ISETCam. For a
pull request it uses the ISETCam branch with the same name as the pull
request's branch when one exists in `ISET/isetcam`, and ISETCam's default
branch otherwise.

When an ISETBio change needs a matching ISETCam change, give the two
branches the same name and push the ISETCam branch first. Merge the two
pull requests close together, ISETCam first: once the ISETCam branch is
deleted, the ISETBio check falls back to ISETCam's default branch.

## Known coverage gap

Nothing pins the optics-dependent mRGC path with golden values: visually
projected RF properties and spatial transfer functions. It was left out on
cost, roughly 20 seconds per case, so it belongs behind an opt-in `FullOnly`
test rather than the core suite. See `docs/todo-science.md` for the details and
for the known NaN surround behavior that the pre-baked circuit tests pin.
