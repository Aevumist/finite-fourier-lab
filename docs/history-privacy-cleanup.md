# Historical provenance after a privacy cleanup

The repository history was rewritten to normalize public identity and repository
URL metadata. Existing commit identifiers therefore changed, including those
whose code was otherwise unchanged. Historical README clone URLs and the root
Cargo package repository URL now use the current public account namespace.

Recorded benchmark measurements were not rerun or relabeled. Raw JSON retains
the source commit identifiers and source/executable hashes captured during each
run. Those historical commit identifiers may no longer resolve through the
rewritten public branch history. They describe the original measurement context,
not a new measurement against a rewritten commit identifier.

For each rewritten snapshot, all Rust files, dependency pins, lockfiles, build
configuration, scripts and numerical measurement data are byte-for-byte unchanged.
The root Cargo.toml differs only in the package repository URL. This metadata
change means its historical source hash, and the entire Git source-tree hash,
cannot be claimed to match the cleaned snapshot. The human-readable linear study
links to the cleaned source and explicitly records this narrow difference.

The cleanup does not establish any additional performance claim. The benchmark
methodology, controls, limitations and proof checks remain as originally reported.

Historical commit identifiers and links remain in the evidence and may still
resolve to retained or cached original history. This cleanup does not
guarantee that the former identifier can no longer be discovered.
