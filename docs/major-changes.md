# Major Changes

This document summarizes changes affecting public APIs, compatibility, or major
implementation paths.

## 2026-12: Examples Renamed Samples

The standalone `s_*.m` programs are now called samples, meaning code
samples, and everything named for them has changed. No aliases are kept:
the old names no longer exist.

| Old | New |
| --- | --- |
| `examples/` | `samples/` |
| `isetbioExampleTest` | `isetbioSampleTest` |
| `ieExampleTest` (ISETCam) | `ieSampleTest` |
| `ieRunTutorialExampleTests` (ISETCam engine) | `ieRunTutorialSampleTests` |
| `s_publishExamples` (ISETCam) | `s_publishSamples` |

The script filenames are unchanged. Code that builds a path with
`'examples'`, calls an old runner, or looks for the engine's old name on
the call stack must be updated. This needs the ISETCam commit that makes
the same change.

"Example" is now reserved for source code examples: the runnable blocks
under an `Examples:` comment in a source file, run by ExampleTestToolbox
through ISETValidate's `ieExamples`. Those are unchanged. Entries below
this one use the names that were current when they were written.

## 2026-12: Full Mode for Tutorial and Example Runs

`isetbioTutorialTest` and `isetbioExampleTest` accept `'mode'`, either
`'core'` (the default) or `'full'`, alone or with `'selection'` or `'start'`.
A script whose source has the comment marker `% SkipUnlessFull` is skipped in
core mode and run in full mode, or when named with `'selection'`. Scripts
marked `% SkipFile`, or under an excluded directory, are skipped in every
mode. Existing calls behave as before.

The option and marker are implemented in ISETCam's
`ieRunTutorialExampleTests`, which now also parses the runners' options, so
this needs an ISETCam from 2026-12-16 or later. `ieTutorialTest` and
`ieExampleTest` accept the same options.

Whole-suite and `'start'` runs now execute the scripts in a second MATLAB
process started with `-noFigureWindows`, so no figure or app window appears
and a run does not take the keyboard focus. Output and the returned run
record are as before. A `'selection'` run still executes in your own session
with figures showing. Pass `'visible',true` or `'visible',false` to override
either default.

Eight mRGC tutorials carry `% SkipUnlessFull`. The three
`t_mRGCMosaicSynthesizeAtStage` tutorials carry `% SkipFile` and are skipped in
every mode, because their examples need lattice and connectivity files that
a fresh checkout does not have. Ten other scripts that were
marked `% SkipFile` but run correctly had the marker removed and now run in
every pass.

## 2026-08: Retinal Mosaic Data Moved to the Stanford Digital Repository

The large retinal data files are no longer stored in the repository. They are
published in the SDR deposit `isetbio-mosaics`,
<https://purl.stanford.edu/vm447vf0975>, and downloaded on demand into an
untracked cache under `data/sdr/isetbio-mosaics/`. All four collections have
migrated: 5 cone lattices, 6 midget-RGC lattices, 27 serialized cone mosaics,
and 21 pre-baked ON-mRGC circuits, about 1.2 GB in total.

Public entry points are unchanged. `mosaicLoad`,
`retinalattice.import.finalConePositions`,
`retinalattice.import.finalMRGCPositions`, and
`mRGCMosaic.loadPrebakedMosaic` take the same arguments and return the same
results; remote resolution sits below them. Every download is verified against
the manifest's SHA-256, and a corrupt cache entry is replaced rather than
loaded.

Behavior that did change:

- A first call for a given file downloads it. Sizes run from 200 KB to 551 MB.
- `data/datafiles/cones/lattices/`, `data/datafiles/rgc/lattices/`, and
  `ganglioncells/mosaics/ONmRGC/` are empty in a fresh checkout. A file you
  generate locally into one of them still takes precedence over the deposited
  copy. Since 2026-12-22 the two lattice galleries are `local/lattices/cones/`
  and `local/lattices/rgc/` instead (see `retinalattice.galleryDir`), so that
  generated lattices do not appear as untracked files in the repository.
- `mRGCMosaic.listPrebakedMosaics` and
  `retinalattice.listPrecomputedPatches` list what the deposit publishes as
  well as what is present locally, rather than listing a directory.
- `mRGCMosaic.loadPrebakedMosaic` returns the directory that actually holds
  the loaded file, which is the cache directory for a downloaded circuit. It
  no longer necessarily joins with the returned filename.

Usage, caching, and troubleshooting are documented in
[sdr-mosaic-data.md](sdr-mosaic-data.md).

## 2026-06: Validation Infrastructure Reorganized

ISETBio and ISETCam now keep their public test runners and validation
infrastructure in top-level `validate/` directories. Runner names are singular
and consistent:

- ISETBio: `isetbioUnitTest`, `isetbioTutorialTest`, `isetbioExampleTest`
- ISETCam: `ieUnitTest`, `ieTutorialTest`, `ieExampleTest`

The tutorial and example runners use `'selection'` to run one script and
`'start'` to run from one script through the remainder of the deterministic
plan. The earlier plural names, positional selector, and `'select'` aliases
were removed during this early-development reorganization.

ISETCam owns the shared `ieRunTutorialExampleTests` engine and `ieTestReport`.
The engine provides cross-repository discovery, isolation, skipping, durable
checkpoints, and consistent reporting. Usage is documented in
[testing.md](testing.md); the shared architecture is documented in ISETCam's
[tutorial/example test architecture](../../isetcam/docs/tutorial-example-test-architecture.md).

## 2026-06: RemoteDataToolbox References Retired

RemoteDataToolbox is deprecated. ISETBio removed its RDT configuration and
obsolete cone-mosaic artifact-publishing examples. The ToolboxToolbox local
hook still configures local validation data and retains inert RDT preference
fields currently required by UnitTestToolbox.

Compatibility references to current `isetvalidate` directory and listing names
remain temporarily while independently maintained repositories migrate.

## 2026-06: Bundled Data Consolidated

The former `dataiset/` and `data/datafiles/` trees were merged into:

`data/datafiles/`

Use `isetbioDataPath` for ISETBio-owned data and `isetRootPath` for ISETCam-owned
data. The move also corrected `isetbioRootPath`, which still reflected its old
source location. Tests cover representative paths and golden values from major
data collections.

## 2026-06: Legacy Eye-Movement Struct API Removed

The `emCreate`, `emGet`, and `emSet` struct API was removed. Cone-mosaic eye
movements now use `fixationalEM`; both `cMosaic.emGenSequence` and
`coneMosaicRect.emGenSequence` use this class.

Mosaic compute methods consume generated numeric paths from the attached
`fixEMobj`, `emPositions`, or an explicit `emPath`. The independent analysis
utility `emFitParameters` remains available.

The external `isetvalidate` script
`isetbioRDT/eyemovements/v_ibioRDT_eyeMovementsPhysio.m` must migrate to
`fixationalEM`.

## Rectangular Cone-Mosaic Window

`coneMosaicRect.window` and `coneRectWindow` use the App Designer
`coneRectWindow_App`. Maintenance improved launch behavior, protected the
window from absorption-computation failures, and added GUI smoke tests.

The unused GUIDE implementation remains in
`cones/rectangular/coneMosaicWindow.m` and `.fig` pending confirmation that the
App Designer window covers all required workflows.
