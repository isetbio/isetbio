# Test status snapshot, 2026-12-12

A one-time run of every ISETCam and ISETBio unit test, tutorial and example,
plus a direct run of each ISETBio script the smoke runners skip. The open
items at the end are what remains to be dealt with.

## Setup

- MATLAB R2025b, batch mode, path set with `tbUse('ISETBioCSFGenerator')`.
- isetcam `main` at `111564fa`; isetbio `main` at `9888d7454`.
- ISET3d was not on the path and the `rgcResources` ISETBio pref was not set.
- Logs are in `local/testStatus_2026-12-12/` on the machine that ran this
  (`local/` is git-ignored, so they are not in the repository).

## Runner results

| Suite | Passed | Failed | Skipped |
| --- | --- | --- | --- |
| ISETCam `ieUnitTest` | 215 | 0 | 0 |
| ISETCam `ieTutorialTest` | 43 | 0 | 1 |
| ISETCam `ieExampleTest` | 130 | 0 | 7 |
| ISETBio `isetbioUnitTest` (core) | 101 | 0 | 0 |
| ISETBio `isetbioUnitTest('full')` | 118 | 0 | 0 |
| ISETBio `isetbioTutorialTest` | 50 | 0 | 24 |
| ISETBio `isetbioExampleTest` | 36 | 0 | 23 |

Nothing the runners execute fails. `'full'` only adds the `FullOnly` unit
tests; the tutorial and example runners have no full mode, so it does not
change which scripts are skipped.

ISETCam skips: `gui/t_guiISETPref.m`, `data/s_daylights.m`,
`development/s_sensorIRSimulation.m`, `development/s_spectraNatural.m`,
`development/s_stereoFundamentals.m`, `gui/s_initFont.m`,
`sensor/readrawsensor/s_Raw2ISET.m`, `sensor/s_sensorIMX490.m`. These were
not run directly.

## The 47 skipped ISETBio scripts, run directly

Each was run in its own MATLAB process with a 15-minute limit, ignoring the
skip marker and the runner's path exclusions.

### Ran to completion (19)

The slowest took 108 seconds, so run time is not a reason to skip these.

Tutorials:

- `mrgc/t_mRGCMosaicBasic.m`
- `mrgc/t_mRGCMosaicCheckerBoardStimulus.m`
- `mrgc/t_mRGCMosaicDynamicStimulus.m`
- `mrgc/t_mRGCMosaicSynthesizeAtStage2.m`
- `mrgc/t_mRGCMosaicSynthesizeAtStage3.m`
- `mrgc/t_mRGCMosaicVisualize.m`
- `mrgc/t_mRGCMosaicVisualizeWithOptics.m`
- `data/t_data_daylights.m`
- `data/t_data_rgcWatson.m`
- `eyemovement/t_fixationalEyeMovementsAndConeMosaicVideo.m`
- `outersegment/underDevelopment_os/t_osCurrentsVsLuminanceLevel.m`
- `retinalshapes/t_retinalShapes2.m`

Examples:

- `conemosaic/s_cmEccentricities.m`
- `conemosaic/s_cmRodIntrusion.m`
- `fovealavascularzone/s_mosaicMask.m`
- `mouse/s_mouseCones.m`
- `quadratureFixation/s_cmQuad01.m`
- `quadratureFixation/s_cmQuad03.m`
- `retinalshapes/s_retinalShapes.m`

"Ran to completion" means no error was thrown; the output was not inspected.
Several of the mRGC tutorials say they need locally configured precomputed
mRGC resources, yet ran here, so they may pass only on a machine that has
those resources.

### Not really exercised: need ISET3d (14)

These return immediately when ISET3d is absent, so they finish without error
but test nothing. Confirmed for `s_ISET3dcmosaic.m` ("ISET3d must be on your
path"); assumed for the rest from their identical run time of about 15
seconds.

- `examples/iset3d/s_ISET3dcmosaic.m`, `s_cmosaicISET3d.m`
- `examples/sceneEye/`: `s_cropWindowExample.m`, `s_eyeAccommodate.m`,
  `s_eyeArizona.m`, `s_eyeDiffraction.m`, `s_eyeLeGrand.m`,
  `s_eyeMovement3D.m`, `s_eyeNavarro.m`, `s_eyeRetinaDistance.m`,
  `s_eyeStereo.m`, `s_retinaShape.m`, `s_schematicEyeModels.m`,
  `s_vergenceAccomm.m`

### Failed (13)

| Script | Error | Cause |
| --- | --- | --- |
| `tutorials/sceneEye/t_eyeDoF.m`, `t_eyeFOV.m`, `t_eyeFocalDistance.m`, `t_eyeIntro.m` | `Unrecognized function or variable 'piDockerExists'` | ISET3d not on the path |
| `tutorials/mrgc/t_mRGCMosaicBasicComputation.m`, `t_mRGCMosaicInspect.m`, `advanced/t_mRGCMosaicEnableSurroundSconeInputs.m` | `You need to add the 'rgcResources' field in your isetbio prefs` (from `rgcResources:13`) | Machine-specific paths not added in `ganglioncells/+RGCMosaicConstructor/+helper/+utils/generateLocalPrefs.m`. Fixed 2026-12-15; see Updates |
| `tutorials/mrgc/t_mRGCMosaicSynthesizeAtStage1.m` | Cannot find `data/datafiles/rgc/lattices/right_eye_midget_ganglion_cells_64deg_mosaic_progress.mat` | File is over 100 MB and not in the repository, as the script's skip note says |
| `tutorials/eyemovement/underDevelopmentReplaceConeMosaicHex/t_fixationalEMTimeSampling.m` (line 54), `t_fixationalEyeMovementsToIsomerizations.m` (line 96) | `Undefined function 'coneMosaicHex'` | Stale: `coneMosaicHex` has been removed |
| `tutorials/eyemovement/underDevelopmentReplaceConeMosaicHex/t_fixationalEMConeSampling.m` | `Unrecognized method, property, or field 'patternSampleSize' for class 'cMosaic'` (in `computeForConeMosaic:65`) | Stale: written for the old mosaic class |
| `examples/optics/s_opticsMarimontWandell.m` | `Computed psf is not sufficiently real` (line 152) | Not diagnosed; looks like a real bug. Fixed 2026-12-15; see Updates |
| `tutorials/cmosaic/t_customHumanConeMosaicsBasedOnAOmeasurements.m` | `Invalid argument at position 1. Value must be of type cell or be convertible to cell.` (in `cell2mat:24`) | Not diagnosed; looks like a real bug. Fixed 2026-12-15; see Updates |

### Timed out (1)

`examples/library/s_mosaicLibrary.m` generates a library of cone mosaics and
saves them into `data/datafiles/cones/`. It wrote 26 files (62 MB) in about 7
minutes and was still building the final 18 x 18 degree mosaic at the
15-minute limit. It is a data generator, not a demo, so the skip is correct.
The generated files were deleted after the run.

## Open items

1. Decide whether to remove `% SkipFile` from the 19 scripts that ran to
   completion. Check first whether the mRGC ones depend on resources that
   only some machines have.
2. Done 2026-12-15 (see Updates): `s_opticsMarimontWandell.m` and
   `t_customHumanConeMosaicsBasedOnAOmeasurements.m` are fixed. Both still
   carry `% SkipFile`, so they join the scripts of item 1. Still open: the
   meridian field question in the second one, described in Updates.
3. Done 2026-12-15 (see Updates): the three mRGC tutorials that needed the
   `rgcResources` pref now run without it. They still carry `% SkipFile`, so
   they join the 19 scripts of item 1.
4. Put ISET3d on the path (with its Docker setup) and rerun the 4 sceneEye
   tutorials and the 14 examples that currently exit early.
5. Update or retire the three tutorials under
   `underDevelopmentReplaceConeMosaicHex`.
6. Not done at all: the `isetvalidate` suite, and a direct run of the 8
   skipped ISETCam scripts.
7. Runner observations from the ISETCam run: the `ieExampleTest` MATLAB
   process exited with status 1 after a completed, all-passing run (cause not
   found), and `ieRunTutorialExampleTests` does not restore MATLAB's working
   directory, which one example leaves changed to `isetcam/local`.

## Updates since the snapshot

The sections above record the 2026-12-12 run and are not rewritten.

- 2026-12-15: `RGCMosaicConstructor.helper.utils.rgcResources` no longer
  errors when the isetbio prefs have no `rgcResources` field. It falls back
  to the same defaults it already used for non-absolute paths, writing under
  the git-ignored `local/rgcResources/`. It still errors when there are no
  isetbio prefs at all. With that change
  `tutorials/mrgc/t_mRGCMosaicBasicComputation.m`, `t_mRGCMosaicInspect.m`
  and `advanced/t_mRGCMosaicEnableSurroundSconeInputs.m` ran to completion
  (MATLAB R2026a, a different machine from the snapshot, `rgcResources` pref
  not set; output not inspected). The pref was needed only to choose where
  figure PDFs are written.
- 2026-12-15: `examples/optics/s_opticsMarimontWandell.m` fixed and runs to
  completion (same setup as above; figures not inspected). The failure was
  in the script, not the optics code. It applied `fftshift` twice to the
  OTF, which leaves DC off by one sample when the sample count is odd. It
  also called `oiCreate('human')`, which since 2023 returns Thibos wavefront
  optics rather than Marimont-Wandell, and it assumed that
  `opticsGet(optics,'psf data')` clips negative values, which it does not.
  The script now uses `'human mw'` and reports that the current and original
  PSF methods agree to numerical precision.

- 2026-12-15: `tutorials/cmosaic/t_customHumanConeMosaicsBasedOnAOmeasurements.m`
  fixed and runs to completion in about 32 seconds (same setup as above;
  figure not inspected). It called `cell2mat` on string values read from
  the CSV file, which current MATLAB rejects because the input is not a
  cell. Those calls now use `char` or pass the string straight to
  `str2double`.

  Not fixed, and flagged with a comment in the tutorial: the parser stores
  the meridian in the field `meridian`, but the two tests that decide
  whether to flip the sign of the x-coordinate read `horizontalMeridian`,
  which is never set. The flip therefore never happens. The shipped data
  (`AO001R_Nasal_v1.csv`, all OD/Nasal) do not call for a flip, so the
  result is unaffected, but OD/Temporal or OS/Nasal data would not be
  flipped. The right fix depends on how the Sabesan lab encodes horizontal
  position and needs a decision from someone who knows that data.

After these updates 8 scripts fail and 24 run to completion.

- 2026-12-16: the tutorial and example runners gained a full mode, and the
  24 runnable scripts were re-marked. This settles open items 1 to 3 apart
  from the meridian question in item 2.

  `isetbioTutorialTest('mode','full')` and `isetbioExampleTest('mode','full')`
  run scripts whose source has the comment marker `% SkipUnlessFull`; the
  default core mode skips them. Naming such a script with `'selection'` also
  runs it. `% SkipFile` and the path exclusions hold in every mode. The mode
  and marker are implemented in ISETCam's `ieRunTutorialExampleTests`, so
  `ieTutorialTest` and `ieExampleTest` accept the same option.

  The 24 scripts:

  - `% SkipUnlessFull` (10): the mRGC tutorials `t_mRGCMosaicBasic.m`,
    `t_mRGCMosaicBasicComputation.m`, `t_mRGCMosaicCheckerBoardStimulus.m`,
    `t_mRGCMosaicDynamicStimulus.m`, `t_mRGCMosaicInspect.m`,
    `t_mRGCMosaicSynthesizeAtStage2.m`, `t_mRGCMosaicSynthesizeAtStage3.m`,
    `t_mRGCMosaicVisualize.m`, `t_mRGCMosaicVisualizeWithOptics.m`, and
    `advanced/t_mRGCMosaicEnableSurroundSconeInputs.m`.
    On 2026-12-17 `t_mRGCMosaicSynthesizeAtStage2.m` and
    `t_mRGCMosaicSynthesizeAtStage3.m` were changed to `% SkipFile`, to match
    Stage1, so 8 remain `% SkipUnlessFull`.
  - Marker removed, run every time (10):
    `t_fixationalEyeMovementsAndConeMosaicVideo.m`, `t_retinalShapes2.m`,
    `t_customHumanConeMosaicsBasedOnAOmeasurements.m`, `s_cmEccentricities.m`,
    `s_cmRodIntrusion.m`, `s_mosaicMask.m`, `s_cmQuad01.m`, `s_cmQuad03.m`,
    `s_retinalShapes.m`, and `s_opticsMarimontWandell.m`.
  - Still excluded by path in every mode (3): `t_data_daylights.m`,
    `t_data_rgcWatson.m`, and `t_osCurrentsVsLuminanceLevel.m`.
  - `% SkipFile` kept (1): `examples/mouse/s_mouseCones.m`. Its header says
    to keep it out of the automated run until the mouse optics are
    revisited.

  Runner results after the change (MATLAB R2026a,
  `tbUse('ISETBioCSFGenerator')`, ISET3d not on the path):

  | Suite | Passed | Failed | Skipped |
  | --- | --- | --- | --- |
  | `isetbioTutorialTest('mode','full')` | 63 | 0 | 11 |
  | `isetbioExampleTest` (core) | 43 | 0 | 16 |

  Not run: the tutorials in core mode, where the 10 mRGC tutorials would be
  skipped as well, and the examples in full mode, which has no
  `% SkipUnlessFull` scripts and so matches core.

- 2026-12-17: the `examples/` directory was renamed `samples/`, so paths
  and names elsewhere in this file are the old ones. It is otherwise left
  as the record of its date. To follow an open item, read:

  | In this file | Now |
  | --- | --- |
  | `examples/...` | `samples/...` |
  | `isetbioExampleTest`, `ieExampleTest` | `isetbioSampleTest`, `ieSampleTest` |
  | `ieRunTutorialExampleTests` | `ieRunTutorialSampleTests` |
  | `s_cropWindowExample.m` | `s_cropWindow.m` |

  Also from this date, whole-suite tutorial and sample runs open no figure
  or app windows unless called with `'visible',true`. See the
  `matlab-testing` skill and `docs/major-changes.md`.

  All four suites passed after the rename, with the counts unchanged:
  `ieTutorialTest` 43 passed and 1 skipped, `ieSampleTest` 130 and 7,
  `isetbioTutorialTest('mode','full')` 63 and 11, `isetbioSampleTest` 43
  and 16.

Found while diagnosing, not acted on: the PSF from `oiCreate('human')` peaks
about one sample (0.6 um) off the center sample, because the Thibos mean
Zernike coefficients for a 3 mm pupil have nonzero tip and tilt. The
wavefront code itself centers correctly: with zero coefficients the PSF is
centered and symmetric.

## Rerunning a skipped script

The runners honor `% SkipFile` even with `'selection'`, so run a script
marked that way by name from its own directory. A script marked
`% SkipUnlessFull` can instead be run with `'selection'` or `'mode','full'`.

```matlab
tbUse('ISETBioCSFGenerator');
cd(fullfile(isetbioRootPath,'examples','optics'));
s_opticsMarimontWandell
```

The loop used for this snapshot is `run_skipped.sh` in the log directory.
