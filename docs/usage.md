# Inputs, configuration, and outputs

Start with the [offline demo](../README.md#run-the-offline-demo) or
[your own submission](../README.md#start-your-own-submission). Generating files
locally does not establish DDBJ acceptance.

## Inputs

`inputs.fasta` is a nucleotide FASTA and `inputs.gff` is a nine-column,
tab-separated GFF3. Both accept gzip files with a `.gz` suffix. A separate FASTA
is required even when the GFF3 contains a `##FASTA` section. FASTA identifiers are
the first whitespace-delimited token after `>`; they must be unique and have
nonempty sequences. Every GFF3 sequence ID must match a FASTA identifier exactly.

GFF3 columns are `seqid`, `source`, `type`, `start`, `end`, `score`, `strand`,
`phase`, and `attributes`. Coordinates are one-based and inclusive. Use GFF3 `.`
for unavailable fields, not CSV-style empty cells or `NA`; CDS phase should be
`0`, `1`, or `2` and coding strand `+` or `-`. `ID` and `Parent` attributes express
the feature hierarchy; a gene row is not required for a coding transcript.
Parent lists and percent-escaped IDs follow the rules in
[input integrity](execution-integrity.md). `doctor --config` checks columns,
coordinates, FASTA IDs, and sequence-ID correspondence. It names the input file
when it encounters a format or gzip error. It stops reading GFF3 at `##FASTA`
and does not perform full biological validation.

The main pipeline selects one mRNA/transcript per parent gene; the ranking is
[described in the README](../README.md#gff3-feature-handling). It also trims trailing
Ns, optionally normalizes N runs, and adjusts gene models. Thus `pack` is
not a sequence-preserving annotation update. Use
[`prepare-update`](annotation-updates.md) for an existing assembly whose bases
and CDS locations must remain unchanged.

## Avoiding overwrites

Rerunning in the same `project.output_dir` can replace logs, plots and reports.
Keep your own files outside `final/`. `prepare-update` requires a new output
directory. Choose a new TSV path for `review-submission` because it can replace
an existing file.

For `msspack internal`, give each output a distinct path, including `--output-gff`.
Keep `--log`, `--output-log`, `--extract-log`, `--genes-with-stops` and
`--updated-genes` separate from all inputs, including `--padding-log`.
Before writing, the command checks resolved paths and detects hard links to
the same existing file. On macOS, it treats missing paths that differ only in
case or Unicode composition as the same path. This precaution can reject
distinct names such as `out` and `OUT` on case-sensitive macOS volumes.
In-place transformations still work. For example, `gapjust` can write its
FASTA and GFF back to their respective input paths.

`init` and `demo` refuse to overwrite files, including dangling symlinks.
With `--force` they can replace regular files and symlinks at output filenames
without following the links. Parent directories may be symlinks. Neither
command replaces directories or special files such as FIFOs. `demo` checks all
destination filenames and reads the entire bundle before writing. It replaces
only bundled files, one at a time, leaving unrelated files and old results in place.

Without `--force`, both commands stop if another process creates a destination
file after the initial check. On filesystems without hard links, they still
create files exclusively, but readers may see a partial file during the copy.

## Configuration and overrides

Use a regular TOML file or a symlink to one for `--config`. Commands may reread
the file to check for changes. Named pipes (FIFOs) are unsupported. If a script
generates the config, save it to a temporary TOML file and keep it in place
until the command finishes.

The loader rejects unknown sections and keys, wrong value types, and non-finite
numbers. Missing optional keys use loader defaults. Required keys must be
present. Empty strings are accepted only for settings that allow them,
not as a general missing-value convention. Quote dates and genetic codes as in
the starter file. TOML date literals are not accepted for string-valued dates.

Input, output, local database, and tool-cache paths in the config are resolved
relative to the **config file's directory**, not the shell's working directory.
`~` is expanded; `$VARIABLE` is not shell-expanded inside TOML path strings.
If `project.output_dir` is omitted, outputs go to `build/<project.name>/` beside
the config. Set `project.output_dir` explicitly to write elsewhere.
CLI file paths such as `--config`, `--ann`, and `--output-dir` are relative to
the working directory.

Project writers refuse an output directory that resolves to the filesystem
root or your home directory, including through a symlink. They stop before
creating a lock or writing any files. A subdirectory such as `~/build/demo` is valid.

`doctor --config` reports unsafe targets and checks that the project output
and database directories or their nearest existing ancestors are writable and
searchable. It checks the output directory's
[`build-manifest.json`](execution-integrity.md#damaged-build-manifest) and the
database root's [`manifest.json`](execution-integrity.md#database-root-snapshots)
when present and reports problems with both in one pass. These read-only checks
create no directories, locks or test files and cannot guarantee later writes.

Database-root precedence, highest first:

1. Nonempty `--db-dir` on `run` or `db status`.
2. Nonempty `MSSPACK_DB_DIR` environment variable.
3. `databases.root`, defaulting to `msspack_db` beside the config.

Relative database-root overrides, including `--db-dir`, are also resolved from
the config directory. An explicit `busco.download_path` independently overrides
`<database-root>/busco`. There is no general environment-to-TOML override mapping.

Use a dedicated database directory. If `manifest.json` belongs to another
application, leave it in place and choose a different database root.

`run --no-busco` skips BUSCO. Both `run` and `pack` accept `--no-validate` to
skip configured DDBJ validation without editing the config. `run --no-report`
still generates plots. `pack` omits BUSCO, plots and the HTML report.
Use `plot` for standalone figures or `report` to create or reuse the plots
and write the HTML report.

Set both `busco.run_cds` and `busco.run_genome` to `false` to disable BUSCO in
the config. Standalone `busco` requires at least one comparison mode after
overrides. Use `--cds` or `--genome` to enable a disabled mode. Other config
validation still occurs before overrides.

Standalone `busco` prepares intermediates and preserves the published submission.
Its `--clean-cache` flag removes temporary BUSCO workspaces for the configured
output directory under the project lock before the comparison. See
`msspack busco --help` for lineage, thread, mode and auto-lineage overrides.

The starter config is not an exhaustive schema or a list of omission defaults.
In particular, its BUSCO `threads = 8`, `sample.linkage_evidence = "proximity ligation"`,
product replacement patterns, hold date, and metadata are explicit example values.
Omitting them yields 1 BUSCO thread, `"paired-ends"`, no replacement patterns,
no hold date, or a required-field error as appropriate.

Useful settings omitted from the starter file include:

| Key | Omission default | Meaning |
| --- | --- | --- |
| `pipeline.gapjust_gap_len` | `100` | Normalized internal gap length, in bases |
| `pipeline.gapjust_min`, `pipeline.gapjust_max` | `80`, `120` | Lower bound for expanding shorter gaps / upper bound for shrinking longer gaps, in bases |
| `pipeline.replace_product_with` | `"hypothetical protein"` | Replacement for configured product patterns |
| `pipeline.validate_with_parser`, `pipeline.validate_with_transchecker` | `true`, `true` | Enable validation in `pack`/`run` |
| `tools.java` | `"java"` | Java executable |
| `tools.java_heap` | `"16G"` | Java maximum heap setting |
| `tools.cache_dir` | platform cache | DDBJ tool cache location |
| `tools.gff3sort` | unset | Legacy accepted setting, ignored; sorting always uses the internal sorter |

The accepted keys/types and omission defaults are defined in
[config_loading.py](../src/msspack/config_loading.py); allowed values and ranges
are checked in [config_validation.py](../src/msspack/config_validation.py).
Annotation identity and query/subject coverage thresholds use percentages
(0–100); `pfam_min_domain_coverage`, `near_top_bitscore_ratio`, and
`min_token_score` use fractions/scores in 0–1. These are filtering settings,
not estimated probabilities of a correct biological assignment.

## External tools and validation

See the [full run setup](../README.md#prepare-the-tools-for-a-full-run) for
external tools and the DDBJ agreement. If you enable functional annotation,
remote databases and taxonomy lookup can require network access even with
`--no-busco --no-validate`.
The optional demo `config.functional.toml` uses the bundled local protein
reference without downloading annotation databases, but requires DIAMOND.

DDBJ validation requires Java, bash, and separately installed Parser/transChecker.
`tools install` and `tools list` accept `--cache-dir`, but do not read a project
config. For a custom cache, pass the same absolute directory to `tools install`
and set it as `tools.cache_dir` in the TOML. The default is
`~/Library/Caches/msspack` on macOS, or `$XDG_CACHE_HOME/msspack` on Linux when
XDG_CACHE_HOME is absolute (otherwise `~/.cache/msspack`).

`tools install` checks all component names before downloading. Names are
case-insensitive and default to `parser transchecker`. You can also request `ume`.
The command reuses a valid installation unless you pass `--reinstall`. Each
component is replaced separately, after its archive, files and metadata pass
verification. If another installation of the same component is in progress in
that cache, wait for it to finish and retry.

`tools list` checks the newest cached version of each component. If its files
or `.msspack-install.json` fail verification, the list omits that component
and keeps other verified tools. It never falls back to an older version.
Use `doctor --config` with your project TOML to check the cache location and
see how to reinstall a damaged tool. Disabled checks remain optional.

`validate --ann FILE --fasta FILE` always requests **both** DDBJ tools, even if
`--config` disables pipeline validation. Its optional config supplies Java/cache
settings; without it, platform cache and `java` with a `16G` heap are used.
Standalone validation writes `logs/` and `validation/` beside the resolved
annotation file regardless of `project.output_dir`. It does not upload a submission.

Even different pairs share those outputs. Standalone `validate` holds
`.msspack-output.lock` in the resolved annotation directory through the summary
write. If another msspack writer holds the lock, validation stops before tool
lookup and leaves the outputs unchanged. Wait for the writer to finish and
retry the same command. Leave the lock file in place after release. To validate
pairs concurrently, put their annotations in separate directories.

The annotation, FASTA and optional config must be regular files or symlinks to
regular files. Before creating the lock file or directories, `validate`
rejects redirected output directories, linked or special output files, and
outputs that would overwrite an input. This check covers the lock file, logs,
tool results, translated FASTA files, the summary and both cache records under
`logs/.msspack-cache/`. Existing regular outputs can be reused.

`doctor --config` requires a BUSCO executable and usable database directory
when either comparison mode is enabled. The demo config disables DDBJ validation
but inherits `busco.run_cds = true`. Standalone `doctor` can therefore report
BUSCO missing even when the offline demo succeeds. Both BUSCO checks are optional
with both modes disabled or during `run --no-busco` preflight. Without a config,
`doctor` treats BUSCO as optional. It neither runs BUSCO nor verifies lineage contents.

## Submission review

With `pipeline.feature_with_gap = "misc_feature"`, the final annotation retains
the joined coding fragments and a note when a gap-adjusted mRNA and a coding
replacement identify the same transcript and locus. An independently annotated
mRNA or a locus with multiple feature candidates is retained for review.

The review lists the coordinates and locus tags of short CDS introns and
same-strand introns shared by distinct loci. The historical
`pipeline.min_artificial_intron_size` setting controls the short-intron reporting
threshold. A short intron alone does not justify `artificial_location`.
Use the review and the available splice or assembly evidence to decide how to
represent each flagged feature.

`pack`, `run`, and `organelles` write `submission-review.tsv` beside the
published ANN/FASTA files. The table reports missing WGS coverage, CDSs under
93 coding bases (including the terminal codon, when present), one-base CDS
segments, shared segments on the same strand at distinct loci, and tRNA
gene/product mismatches. Partial CDSs are flagged for separate review. Warnings
include locations and locus tags and require a decision from the curator or
submitter. They do not change models or replace Parser/transChecker.

Review an existing MSS ANN without rebuilding or validating its sequences:

```bash
msspack review-submission --ann input.ann.txt --output submission-review.tsv
```

Apply only changes agreed for the submission:

- `inputs.exclude_contigs` accepts exact FASTA IDs, such as
  `["contig_to_exclude"]`, from an already reviewed contamination screen. It
  filters both staged inputs before processing and BUSCO. Unknown IDs and
  removal of every record are errors. The input-copy logs and metrics record
  the removed IDs, sequence lengths and GFF feature counts.
- Set `sample.locus_tag_digits = 5` and
  `sample.locus_tag_number_prefix = "g"` to normalize identifiers such as
  `g1` and `MyTag_g1` to `MyTag_g00001` in the GFF and its references.
  Set the prefix option only for identifiers that use that numbering scheme.
- Set `pipeline.omit_redundant_mrna = true` if DDBJ requests it. The final
  conversion omits an mRNA only when one same-locus CDS represents its
  exact ordered, stranded intervals and qualifiers. Numeric coordinates
  of partial CDS ends may match the mRNA; their partial markers stay on
  the CDS. Unmatched transcripts, UTRs, and transcript-specific annotations
  are retained. The default emits coding mRNAs.

## Outputs and interpretation

Paths below are relative to `project.output_dir`:

| Path | Contents |
| --- | --- |
| `final/<sample.locus_tag>.ann.txt` | Headerless, five-column MSS annotation: entry, feature, location, qualifier, value; blank cells continue the current entry/feature |
| `final/<sample.locus_tag>.fasta` | MSS nucleotide sequences with `//` after each entry, not plain FASTA for arbitrary downstream tools |
| `final/ddbj-validation-summary.json` | Published validation status and individual tool checks. Disabled validation records `not_run` |
| `final/submission-review.tsv` | Advisory warnings with entry, feature, locus tag and location |
| `intermediate/` | Numbered prepared FASTA/GFF and annotation tables (`ID`, `Description`, `Locus_tag` for the core annotation tables) |
| `logs/` | Per-stage logs, metrics JSON, and ID/duplicate audit tables |
| `build-manifest.json` | Recorded pack and run outcomes, publications, stage execution/cache decisions, timings and optional plot/report metadata |
| `plots/pipeline-flow-summary.tsv` | Columns `metric`, `value`, `unit`, `description` |
| `plots/pipeline-event-counts.tsv` | Columns `metric`, `label`, `count`, `unit` |
| `plots/pipeline-gene-flow.tsv` | Columns `source`, `target`, `count`, `source_label`, `target_label`, `source_stage`, `target_stage` |
| `plots/pipeline-gene-flow.sankey.svg` and `.pdf` | Gene-flow diagram |
| `plots/coordinate-duplicate-gene-models.tsv` | Kept/removed model feature rows for all duplicate removals; figure limits do not truncate this table |
| `report/index.html` | HTML report linked to the other outputs; keep the output directory together when moving it |
| `busco/` | Optional CDS/genome comparison summaries and figures |

To regenerate plots or the report after a move or copy, keep the complete
output tree, including `logs/`, `intermediate/`, hidden generation directories
and the `final/` symlink where present. Use a config whose `project.output_dir`
selects the new location. A relative setting follows the copied config.

For `plot` and `report`, absolute artifact paths under the `outputs.root`
recorded in `build-manifest.json` refer to the same locations under the current
output directory. A missing local file can leave a link out or stop plotting,
even if the original still exists. Relative and external paths keep their
usual meaning. This does not rewrite pack history, relocate inputs or change
BUSCO input checks. Without a recorded absolute root, older paths cannot be
reliably mapped to a new location.

Event counts mix genes and transcripts as indicated by `unit`. Events at different
stages can affect the same gene; do not sum them to obtain unique affected genes.
Gene-flow `count` values describe transitions between stages, not independent
biological replicates. A missing optional BUSCO or annotation result is not a zero
score. Check each tool in the validation summary. Only `passed` indicates
success for that tool. See the README's
[validation description](../README.md#example-outputs) for the tool count checks.

Check `build-manifest.json` for the command you ran. Look for `completed` in
`run.status` for the whole workflow or top-level `status` for `pack`. Files in
`final/` can survive a failed attempt. See [failure recovery](execution-integrity.md#recovering-from-a-failed-run)
to match timestamps and published generations.

In `report/index.html`, **Pack summary** and **Stage metrics** describe the
recorded pack. The table follows manifest order and groups each stage's metrics
under one execution time. For **Reused** stages, that time covers the cache
check. Counts and metric status come from the original computation. A stage can
run and record a `skipped` step. Older manifests without stage output lists
show unverified files from `logs/`, which can include leftovers.

Each recorded stage has `duration_seconds` and `ran`. A value of `ran = false`
indicates cache reuse. An unchanged rerun can still publish
another complete generation. See [cache integrity](execution-integrity.md#cache-identity-and-database-integrity)
for invalidation rules and `run --force-compute`.
