# Input and output integrity

GFF3 parent lists are split before percent decoding, so an ID containing `%2C`
remains one identifier. Coordinate duplicate removal preserves features with a
surviving parent. Transcript extraction is shared by padding and annotation,
accepts child-first input, and applies the initial CDS phase in transcription
order after splicing. A `gene` row is not required for a coding transcript.
Parentless transcripts participate in annotation tables and pipeline metrics as
gene models identified by their transcript IDs. Their generated locus tags use
that ID with the configured prefix, and padding uses the transcript's strand.
Isoform selection uses the declared transcript span even when CDS/UTR rows appear
first. Without exon rows, frame and padding adjustments retain the combined
CDS/UTR span. MSS conversion joins repeated CDS IDs directly under a gene or
without a parent; anonymous gene-direct CDS rows are grouped by their parent.
Distinct gene-direct CDS IDs remain separate coding units throughout extraction,
frame/padding adjustment, functional annotation, BUSCO, and MSS rendering. A
single gene-direct coding unit retains its parent ID in extracted FASTA and
annotation tables; multiple units use their CDS IDs. Gene-level plots count the
parent once, prefer the source order existing/reference/Swiss-Prot/UniRef90/Pfam/CDD,
and show the most actionable consistency status (review, resolved, unannotated,
no close-family peer, consistent). Per-CDS evidence remains in the TSV files.
Stop-containing genes retain the existing gene-wide CDS-to-misc conversion policy;
converted feature counts and distinct converted gene counts are recorded separately.

Gap normalization shifts coordinates after a changed N run. Boundaries within
the run retain their offset where possible and are clipped to the last retained
N when the run shrinks. Removing a complete annotated feature with a zero-length
gap is an error. In MSS conversion, an exon/CDS segment entirely within an N run
retains its uncertain location; the configured gap policy applies to the whole
feature whenever any segment overlaps a gap.
The same policy applies to gene-direct and parentless CDS features.

Supported semicolon repairs run before strict GFF parsing and gap normalization.
Their changes remain in `04.fix-gff-semicolons.log` and its metrics JSON, even
though that stage now runs earlier. Empty sequences after terminal-N removal
are errors; they are not silently removed or emitted with an invalid source.
BUSCO input CDS extraction also uses the repaired GFF with the original genome
coordinates. Its `proteins` mode translates with the configured genetic code,
strand, and initial CDS phase. Locus-tag padding changes identifier attributes
and references without changing sequence IDs, free-text metadata, or embedded FASTA.

## Submission publication

The sample locus-tag prefix is also used in output filenames. Configuration rejects
POSIX/Windows path separators and colons before creating output directories.

`pack` builds candidates in `.msspack-work/final/` under the output root.
Stage `18.review-submission` writes a six-column `submission-review.tsv` or
reuses the content-verified result for that annotation, FASTA and config. The
[built-in checks](usage.md#what-stops-submission) apply on every attempt,
including cache hits and `--no-validate`. During generation, review hashes
the ANN and FASTA streams before decoding or translating line endings and
compares them with the fingerprints used for finding IDs. A combined build
uses the nuclear review's ANN digest for the organelle comparison. Standalone
`organelles` fingerprints an explicit companion before loading records.
Both reads of the companion ANN must match that digest.

The gate takes its six-column TSV from the built-in writer or a verified
stage cache. It has no option to import a replacement TSV. The writers hash
both the TSV and the decision record as they are written. The reader checks
the exact TSV bytes it parses against the expected digest before saving
decisions. It also checks record structure and required fields for each
warning code. For example, shared loci must have at least one possible
separator between distinct, unpadded tags. A tag can itself contain commas.
The ANN reader checks each original tag and reports ambiguous rows as
errors. The displayed list alone cannot identify every original boundary.
Review verifies both output files again before validation or publication.
A change during the review stage stops the build and prevents reuse of the
replacement. Each attempt independently evaluates the
[review exceptions](usage.md#review-and-retry) against the current files.
One snapshot of requested approvals applies throughout the invocation,
including both targets of a combined build. The Python entry points capture
explicit overrides before loading the config. A detected change stops the
attempt. If it occurs during organelle preparation, the nuclear pair may
already be published. Retry with the revised decisions.
Unresolved warnings stay pending with empty reasons. They allow publication
and official validation to proceed. Errors and invalid approvals still stop
the build. After review and any enabled external checks succeed, `pack` publishes the annotation, FASTA, full TSV,
`submission-decisions.toml` and official tool summary together to `final/`.
Keep the config and inputs stable during a command. The publisher
rechecks the candidate, decisions, approvals and any companion ANN after
copying and before switching `final/`, or before returning a reused generation.
The selected generation's ANN, FASTA, TSV and decision bytes and their stamped
signatures must match the review. The publisher checks that directory directly,
without scanning retained generations. It also compares the validation files
with the successful job outputs, accounting for path changes in published JSON.
A change detected at that point leaves the previous generation active.
Logs, plots, reports and the build manifest can change independently of that pair.

Publication requires a nonempty list of regular source files. Source symlinks
are rejected. Basenames must be distinct on the destination filesystem, which
also reserves `.msspack-generation.json` for the generation stamp. The publisher
checks copied content against source fingerprints before switching `final/`
and rechecks the sources for changes during copying. It verifies JSON bytes
before relocating paths and records the resulting fingerprints in the stamp.

`pack --gzip` compresses the reviewed pair inside the new generation after
any enabled validation. The stamp includes the compressed file hashes.
Before publication or reuse, the publisher checks the decompressed bytes
against the plain source hashes. Changing `--gzip` changes the required
files for publication while leaving the review and validation inputs intact.

Reuse requires exactly the stamped files and the stamp itself. Each must be a
regular file with no other hard links. Missing, extra, linked or changed members
cause a fresh generation to be built. Keep extra files outside `final/` if they
should remain visible across runs.

On Linux/macOS, `final/` points to a complete directory under
`.msspack-generations/`. The pointer is replaced atomically. Consumers requiring a
stable snapshot across several file reads should resolve `final/` once and read
both files from that resolved directory. Existing generations remain available;
they are not automatically deleted while another reader could still use them.

Upgrading a legacy real `final/` directory requires a directory-to-pointer
migration. Windows uses a complete-directory rename instead of a symlink. These
transitions can briefly leave `final/` absent, but never publish half of a pair.
On an ordinary failure the old directory is restored. If interrupted between
renames, `.msspack-previous-final/` retains the old pair and the next publication
recovers it. This is a filesystem limitation of replacing a nonempty directory;
subsequent POSIX pointer updates do not have that gap.

Project-changing commands hold an OS-backed `.msspack-output.lock`. Another
writer to the same resolved output directory fails with an actionable error.
Nested stages in a single operation share the lock, and the OS releases it after
a process exits. Run independent projects with different output directories;
database sharing continues to use separate database locks.

Output locks, tool installation locks (`.install.lock`) and database recovery
guards (`*.lock.recovery`) stay in place for reuse. Each must be a regular file
with a single hard link. A symbolic link (including a dangling one), an extra
hard link or a special file stops the operation and the error names the lock.
Writers check that the path still names the opened file after locking. Keep
lock files in place while writers are active, as this check cannot prevent
later replacements.

### Editing a config during a command

Project writers keep the TOML bytes they parsed, the resolved config path and
the output root together for one command. Nested writers use the same settings.
For example, `run` checks the config after taking the lock and after preflight,
before starting BUSCO or pack. An edit that redirects output stops the command
without creating a lock or other files in the newly configured directory.

Keep the config in place until the command finishes. Even a comment edit or
retargeting a config symlink can stop a run. Writers check for changes at stage
boundaries and before switching `final/`. Cache entries that depend on the TOML
and the pack manifest identify the bytes used to build the results. If the
file changes, check the intended config and rerun the command. The next command
reads the file afresh.

The output lock does not lock the TOML against editors. These checks cannot
detect every transient change between checks or prevent a concurrent filesystem
change during a write. Work already completed in the original directory can
remain, including a pair published before a later plot or report failure.

## Recovering from a failed run

1. **Identify the attempt.** Check the command's exit status and error first.
   Open `build-manifest.json` in the project output directory. For `run`, read
   `run.status` and `run.error`. Top-level `status` and `error` describe `pack`.
   Compare `started_at` and `finished_at` in both places. A preflight failure
   can leave an older `completed` pack record, and a standalone command can
   retain an earlier `run` record. An early error may prevent any update.
2. **Find the active files.** Check `publications.nuclear` and, if applicable,
   `publications.organelles`. Each `status` describes the attempt. The
   `generation` and `path` identify the active publication when available,
   even if the attempt says `failed` or `not_run`. Compare `path` with the
   resolved `final/` directory for that submission. A failure before publication
   leaves the previous pair in place, if one exists. A plot or report failure
   can leave a new pair with status `published` despite a failed `run`.
   Check that generation's `ddbj-validation-summary.json` for tool results.
3. **Diagnose and retry.** Inspect `logs/` and the failed candidate. For
   built-in findings, open the reported `.msspack-work/review-*/submission-review.tsv` or
   the reported `organelles/.msspack-work/candidate-*/submission-review.tsv`.
   Check `submission-decisions.toml` beside that TSV for pending IDs.
   The TSV in `final/` belongs to the active generation. A parsing or write
   failure may leave no complete report for that attempt. Never copy candidates
   into `final/`. Fix the reported cause and rerun the same command. Verify the
   new timestamps and outcomes.

A combined build publishes nuclear output first. If organelle preparation
fails, the error identifies the published nuclear output and the active
organelle generation under `organelles/final/`, if any. A standalone
`organelles` command records a failed attempt even if the explicit nuclear
companion is missing, empty or unreadable. The previous generation remains active.

Nuclear review uses a new private directory for each attempt. A previous
stage location in the manifest is a cache hint. Reuse still requires the
usual input, output and implementation checks. The same cache record must
identify the current ANN, FASTA and config digests and the exact TSV bytes
copied on a hit. The build evaluates decisions again and checks the new cache
record against the review. If verification fails, the manifest omits the
reuse hint and the file at the cache path stays intact. A verified stage
records the current attempt's TSV on both hits and misses. If a later
step fails before publication, stderr
shows the completed review counts and the retained TSV and decision paths.
Neither path edits a previous report or decision record. Organelle review
uses its own fresh candidate directory.

Standalone `validate` holds the resolved ANN directory lock and writes
`submission-review.tsv` and `submission-decisions.toml` together in a new
`validation/review-*/` directory. This leaves earlier diagnostics and any
inputs pointing to them intact. When given a config, validation uses its
`[project.approvals]` unless overridden and rechecks the parsed config's
content through tool execution and reuse. Keep the ANN, FASTA and config
paths pointing to the same files throughout validation. Changing a symlink
target can stop the command even when the new file has identical contents.
Pending warnings do not prevent either tool from running. Use a copy of
the pair outside `final/` to avoid adding validation files to a stamped
generation.

Builds verify the validation summary even when both tools are disabled.
Publication also checks the JSON bytes produced by relocating paths.
The shared preflight checks all enabled jobs' logs and outputs. After tool
lookup, validation rechecks the reviewed inputs and destinations. Each
starting worker checks the inputs and its own destinations before cache
invalidation and tool execution. Fresh jobs share a private copy of the ANN
and FASTA verified against the review digests. Each worker also compares
the copies' hashes with the input fingerprints it will save in the cache,
including when Python calls `run_validation` without a review context.
Cache hits need no copy.
Validation fingerprints logs and translations in private directories and
checks them after moving them into place. It checks for input collisions
before removing an old cache record and creates the new record exclusively.
The transChecker CDS catalog and Parser overlap checks hash the ANN bytes
they read against the built-in review. After both jobs finish, validation
compares all enabled logs, translations and results with the fingerprints
from each successful job, including on cache hits.
Both Parser and transChecker cache keys include the ANN and
FASTA digests from the built-in review in addition to the usual dependency
checks. Changing only the approvals still allows reuse of valid tool results.

The validation summary records the outcome of each job, including local cache
checks. A tool can finish successfully and still have a failed job if an input
changes during validation. Check the component's `message` in
`ddbj-validation-summary.json` alongside its log. A skipped check is `not_run`.
A completed or reused check keeps its own result. Even if tool lookup fails,
validation protects the input paths and file identities, including the
review, decisions and any approval file redirected to `validate` on stdin.
If an input has moved to a result or summary path, the command preserves
that file and reports the failure without overwriting it.

### Damaged build manifest

Commands that update `build-manifest.json` check it under the output lock before
changing project artifacts. An existing path must point to a regular file
containing a UTF-8 JSON object. Keys must be unique within each object, including
nested objects. For example, `"status"` and `"sta\u0074us"` decode to the same key.
The error names the file and duplicate key.

A duplicate key, a dangling link, a pipe, invalid JSON or a number that decodes
to infinity or NaN (including `1e9999`) stops the command and leaves the manifest
and published output intact. Writers reject non-finite numbers before replacing
the file. `--force-compute` cannot bypass this check.

Standalone `report` checks a few more fields before refreshing plots, even with
`--force`. When present, `stage_summary`, `runtime` and the `input`, `processed`
and `delta` groups in active BUSCO comparison metrics must be JSON objects.
Pack and stage durations displayed in the report must fit in a finite float.
These errors identify the manifest and field and leave the manifest, plots
and HTML unchanged. Missing optional fields and legacy stages without recorded
outputs still work. During `run`, the same checks apply when writing the HTML,
after plots have been prepared.

Wait for any project writer to finish. Move the damaged manifest to an unused
path, leaving `final/` and `.msspack-generations/` intact. Restore a valid backup
for this project and retry. Without a valid backup, rerun `pack` or `run` with
the intended config. The new manifest cannot recover previous metadata.

## Cache identity and database integrity

Stage cache records and `.msspack-generation.json` must be regular files
containing readable JSON objects. Duplicate keys at any depth, non-finite
numbers or invalid JSON prevent reuse. The next successful stage run writes
a fresh record, and publication builds a fresh generation for an invalid stamp.

Stage cache identity includes all Python sources in the installed msspack package,
in addition to declared input/output content hashes and settings. Changing a
transitively imported helper invalidates caches without requiring a version bump.
Pipeline external commands and validation Java commands include executable content
fingerprints, so replacing a binary at the same pathname invalidates its cache.
BUSCO manifests record content hashes of configuration, source inputs, and compared
stage inputs. Plots, reports, and taxonomy inference exclude results whose inputs
have changed. A `run --no-busco` marks retained BUSCO results skipped and excludes
them from current outputs without deleting the historical summaries.

Materialized databases and content-addressed objects are checked against recorded
digests before reuse. DIAMOND and Pfam indexes include builder identity and content
hashes. A different builder gets a separate index location; corrupt files are
rebuilt under the existing database locks. This does not automatically select a
new upstream database release: changing the configured source is still explicit.
CDD support-file versions are checked against their expected content hashes and
provenance before reuse; corrupt versions are rebuilt under the version lock.

`run --force-compute` keeps existing stage caches until preflight passes. When a
stage runs, it invalidates only its own record in the `.msspack-cache` directory
beside its first declared output. A successful stage writes a fresh record. For
example, pack can reuse unchanged preparation completed by BUSCO earlier in the
same forced run. Skipped stages keep their caches. A failure leaves unvisited
records intact.

The refresh applies to this run's output directory and includes parallel
validation jobs and plots. It ends even if a job fails. Independent projects
and subsequent ordinary runs still use the usual content checks for reuse.

The workflow never searches the output tree for directories named
`.msspack-cache`. It preserves unrelated files, nested project caches, downloaded
databases and published generations. Force refuses unsafe broad roots, overlaps
with managed database or tool directories, and links that redirect the configured
output, active stage outputs or cache records, including links in their parents.
The published `final/` pointer and standard macOS aliases such as `/tmp` for
`/private/tmp` remain supported.

Each shared database writer records the lock file's identity from the descriptor
it created and checks the path again before entering the protected work. If
metadata writing or heartbeat startup fails, the writer removes the lock only
if the path still names that file. Normal release uses the same check. Heartbeats
stop on a missing or replaced path and update the open file where supported.
The identity check and unlink are separate operations. Do not move or replace
locks while writers are active.

A waiter can recover a lock on this host if the recorded PID has exited or
two valid, distinct kernel boot UUIDs prove a reboot, even if the PID has been
reused. Letter case does not change a UUID. If either boot ID is missing or
invalid, recovery requires confirming that the local PID has exited. These
rules apply to v1 records and legacy records without a `format` field.
Waiters leave locks from other hosts or unfamiliar formats in place.

An expired heartbeat alone never triggers recovery. At timeout, check the
reported owner and last update. Diagnostics omit invalid fields and report
an unknown owner for unreadable records, duplicate keys or files over 16 KiB.
If the owner is unknown or unreachable, verify that no writer is active
before removing the lock manually.

### Database root snapshots

Use `build-manifest.json` under the project output for the run's database
resource snapshot (`databases.resources`), or `msspack db status` for the
current inventory. During the 0.8.x migration, `run` still refreshes an existing
shared-root `manifest.json` for legacy readers. The last writer wins. Automatic
shared-root refreshes are scheduled to end in 0.9.

`run` creates missing snapshots only in project-local roots. An explicit
`write_database_manifest()` call can create a snapshot in either kind of root.

Before starting pipeline work and again before writing, `run` checks the
database root's `manifest.json`, even with `--force-compute`. An existing file
must contain an msspack schema 1 snapshot or the legacy `{}` marker. Duplicate
keys at any depth stop the refresh and leave the file intact. Moved
databases are supported. Symbolic links, files with other hard links and
special files are rejected. These checks do not lock the file against concurrent
edits. A change detected at the second check can fail the run after `final/`
was published.

If the file belongs to another application or a newer version, leave it intact
and choose a separate `--db-dir`. For a damaged msspack snapshot, wait for other
writers to finish, move it aside and restore a valid backup if available.
Rerun the command. Without a backup, only a project-local snapshot is recreated.
