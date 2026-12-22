# Midget-RGC source lattices

Nothing is stored in this directory any more. It is kept only for this note.

The retina-wide lattices ISETBio ships with are published in the
`isetbio-mosaics` Stanford Digital Repository deposit,
<https://purl.stanford.edu/vm447vf0975>. They are downloaded on demand,
verified against the manifest checksum, and cached under
`data/sdr/isetbio-mosaics/mrgc_lattices/`, which Git ignores.

Until 2026-12-22 this directory was also the local lattice gallery: the
place where `retinalattice.generatePatch` wrote a locally generated lattice
and its `*_progress.mat` history. Those files then appeared as untracked
files in the repository, which can block a pull. The local gallery is now
`local/lattices/rgc/` (see `retinalattice.galleryDir`), and `local/` is
ignored by Git.

If you generated lattices here before that date, move them to
`local/lattices/rgc/` so that `retinalattice.import.sourceLatticeFile`
still finds them.
