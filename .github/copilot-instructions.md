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
- Teaching material is in `tutorials/` and `samples/`; automated validation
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
- `matlab-testing` — unit, tutorial, and sample validation.
- `matlab-evaluation` — running MATLAB non-interactively from a shell (`-batch`, paths, exit codes).
- `tutorial-sample-authoring` — creating or maintaining teaching scripts.
- `isetcam-pipeline` — Scene, OI, sensor, IP, and display work.
- `sceneeye-maintenance` — sceneEye tutorial/sample cleanup and promotion.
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
unit, tutorial, and sample suites, plus a direct run of the 47 ISETBio
scripts the smoke runners skip. Everything the runners execute passed. Of the
skipped scripts, 19 ran to completion, 14 only exit early without ISET3d, 13
failed, and 1 timed out. Read that file before working on skip markers or the
failing scripts; its "Open items" list is the unfinished follow-up. Remove
this section once those items are resolved.

Those counts are as of 2026-12-12. Fixes made on 2026-12-15 are listed in the
file's "Updates since the snapshot" section; after them 24 of the skipped
scripts run to completion and 8 fail.

On 2026-12-16 the runners gained a full mode and the 24 were re-marked: 10
mRGC tutorials carry `% SkipUnlessFull` and run only with `'mode','full'`,
10 scripts had `% SkipFile` removed and run every time, 3 stay excluded by
path, and `samples/mouse/s_mouseCones.m` keeps `% SkipFile` for the reason
stated in its header. The `matlab-testing` skill describes the mode and
marker.

On 2026-12-17 the three `t_mRGCMosaicSynthesizeAtStage` tutorials were made
a set that is skipped in every mode: Stage2 and Stage3 changed from
`% SkipUnlessFull` to `% SkipFile`, joining Stage1, which leaves 8 mRGC
tutorials with `% SkipUnlessFull`. All three also carry `% UTTBSkip`, and
their examples carry `% ETTBSkip`, because the examples need lattice and
connectivity files that a fresh checkout does not have.
