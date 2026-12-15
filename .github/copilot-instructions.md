# ISETBio AI Instructions

Use this file as the shared startup guidance for AI coding assistants working
in this repository. Load a skill in `.github/skills/` when its description
matches the requested work; skills contain task-specific procedures.

## Repository Context

- MATLAB is the primary runtime.
- Follow the MATLAB coding rules at https://github.com/matlab/rules. Where
  they conflict with the conventions of the file being edited, match the file.
- ISETCam (`../isetcam`) is a required dependency and must be on the MATLAB
  path when ISETBio is used or tested. Reuse ISETCam utilities, including
  `ieTestReport`; do not duplicate them in ISETBio.
- Related local repositories can include `isetvalidate` and
  `tools/UnitTestToolbox`.
- Many independently maintained repositories depend on ISETBio. Before
  changing a public API, path, data location, setup behavior, or integration
  hook, search for likely external callers and prefer a staged deprecation
  unless coordinated cleanup is explicitly requested.

## Repository Layout

- Computational subsystems include `cones/`, `opticalimage/`, `eyemovement/`,
  `ganglioncells/`, `mouse/`, and `wrappers/`.
- Teaching material is in `tutorials/` and `examples/`; automated validation
  runners are in `validate/`.
- Repository-owned data is in `data/`; developer documentation is in `docs/`.

## Universal Engineering Rules

- Keep edits minimal and match nearby MATLAB conventions.
- Reuse established constructors, getters, setters, plotting helpers, and
  object naming conventions before adding utilities.
- Prefer vectorized MATLAB only when it improves clarity or performance.
- Update a function header's `Syntax`, `Inputs`, `Returns`, and `See also`
  comments when behavior changes.
- Do not add dependencies unless necessary and consistent with the repository.
- Use `rg` for content search and `fd` for filename search when available.
- Validate changed code with the narrowest relevant MATLAB diagnostic or test.
  Use `isetbioUnitTest` for the repository-wide unit suite.

## Skills

Activate the matching skill before following detailed workflow guidance:

- `matlab-environment` — MATLAB paths and VS Code setup.
- `matlab-testing` — unit, tutorial, and example validation.
- `matlab-evaluation` — running MATLAB non-interactively from a shell (`-batch`, paths, exit codes).
- `tutorial-example-authoring` — creating or maintaining teaching scripts.
- `isetcam-pipeline` — Scene, OI, sensor, IP, and display work.
- `sceneeye-maintenance` — sceneEye tutorial/example cleanup and promotion.
- `matlab-script-review` — read-only review of scripts against nearby tests.
- `retinal-mosaic-data` — cone and mRGC lattices, mosaics, loaders, and cone-to-RGC connectivity.
- `sdr-mosaic-data` — SDR staging, manifests, ieWebGet registration, and cached retinal mosaic downloads.

Skills are canonical in `.github/skills/<name>/SKILL.md`. Claude Code discovers
skills only in `.claude/skills/`, so the whole directory is symlinked:
`.claude/skills -> ../.github/skills`. One symlink per repository, not one per
skill, so adding a skill needs no bookkeeping. Link the directory, never the
individual skills — a directory of per-skill symlinks enumerates as symlinks
rather than directories, which tools filtering on "is a directory" will skip.
The same arrangement exists in ISETCam and ISET3D.

## When Uncertain

Choose the smallest implementation consistent with nearby code. Ask before a
choice that materially changes behavior, public API shape, or test expectations.

## Open Work: Test Status Snapshot (2026-12-12)

`docs/test-status-2026-12-12.md` records a full run of the ISETCam and ISETBio
unit, tutorial, and example suites, plus a direct run of the 47 ISETBio
scripts the smoke runners skip. Everything the runners execute passed. Of the
skipped scripts, 19 ran to completion, 14 only exit early without ISET3d, 13
failed, and 1 timed out. Read that file before working on skip markers or the
failing scripts; its "Open items" list is the unfinished follow-up. Remove
this section once those items are resolved.

Those counts are as of 2026-12-12. Fixes made on 2026-12-15 are listed in the
file's "Updates since the snapshot" section; after them 24 of the skipped
scripts run to completion and 8 fail. All still carry `% SkipFile`.

## Open Decision: A 'full' Mode for Tutorial and Example Runs (2026-12-15)

Undecided, nothing implemented. The question is whether scripts that now run
but are marked `% SkipFile` should run only in a 'full' pass, the way
`FullOnly` unit tests do. Do not implement this without asking.

Current behavior:

- `isetbioUnitTest('full')` adds tests whose name contains `FullOnly`; core
  mode drops them. This is a filename convention.
- `isetbioTutorialTest` and `isetbioExampleTest` have no mode. They accept
  only one name-value pair, `'selection'` or `'start'`, and pass a config to
  ISETCam's `ieRunTutorialExampleTests`. That engine skips a file whose path
  matches a pattern, or whose source has a `% SkipFile` marker.

Proposed design, needing no ISETCam change:

1. Add a mode option to both ISETBio runners, such as
   `isetbioTutorialTest('mode','full')`, with core as the default. Extend the
   argument parser so `'mode'` can be combined with `'selection'` or `'start'`.
2. Mark full-only scripts with a new comment marker, such as `% FullOnly`, in
   place of `% SkipFile`. Use a marker, not a filename, so tutorials that
   others call by name are not renamed.
3. In core mode, pass the engine's existing but unused `conditionalSkipFcn`
   config field a function that skips files carrying the marker. In full
   mode, pass none.

Known limits:

- Path-pattern skips are applied before any marker is read. Scripts under
  `data/`, `underDevelopment`, `development`, or `library` stay skipped in
  every mode unless they are moved or the mode also relaxes the patterns.
  Among the runnable scripts this covers `tutorials/data/t_data_daylights.m`,
  `tutorials/data/t_data_rgcWatson.m`, and
  `tutorials/outersegment/underDevelopment_os/t_osCurrentsVsLuminanceLevel.m`.
- The mode option changes the runners' calling convention. Existing calls
  would keep working.

Still to decide:

- Whether to do this at all, or simply remove `% SkipFile` from scripts that
  run.
- Which of the 24 runnable scripts become full-only and which run every time.
  The suggestion on the table was full-only for the mRGC tutorials, as the
  heaviest, and every-time for the rest.

Remove this section once the decision is made and acted on.
