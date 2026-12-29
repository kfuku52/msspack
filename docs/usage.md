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

`msspack internal fasta-to-mss --input genome.fa --output submission.fasta.gz`
writes a single gzip file with the usual wrapping and `//` terminators. Use a
direct output path without symlinks. Omit `.gz` for plain text.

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

`run --no-busco` skips BUSCO. `run`, `pack` and `organelles` accept `--no-validate`
to skip Parser and transChecker. [Built-in review](#submission-review) still
runs with this flag or with both tools disabled in the config. `run --no-report`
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
| `pipeline.validate_with_parser`, `pipeline.validate_with_transchecker` | `true`, `true` | Enable the respective official tool during builds |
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

`validate --ann FILE --fasta FILE` first writes and enforces a fresh
`validation/review-*/submission-review.tsv` beside the resolved ANN. It preserves
any `submission-review.tsv` next to the ANN. Unless review reports an error,
it requests **both** DDBJ tools, even with unresolved built-in warnings or
when `--config` disables pipeline validation.
The optional config supplies tool settings and [review decisions](#review-and-retry).
Without it, `validate` uses the platform cache and `java` with a `16G` heap.
Standalone validation writes `logs/` and `validation/` beside the resolved
annotation file regardless of `project.output_dir`. It does not upload a submission.

Standalone validation treats Parser warning exits as failures by default.
For a reviewed trans-spliced CDS whose intervals occur out of genomic order,
you can request the [organelle workflow's check](organelles.md) on any existing pair.

```bash
msspack validate --ann prepared.ann.txt --fasta input.fasta --review-trans-splicing-overlaps
```

With this flag (`validate_existing(..., review_trans_splicing_overlaps=True)`),
Parser exit 2 can pass only if Parser finished normally, every diagnostic is a
JP0082 warning, and each affected CDS declares `trans_splicing` and has multiple
disjoint local intervals. Actual overlaps, unrelated warnings and errors still
fail. Inspect the original diagnostics in the Parser log and the warning count
and review message in the validation summary. The flag leaves built-in review
and transChecker checks in force. A local pass still requires biological review
and does not establish DDBJ acceptance.

Even different pairs share those outputs. Standalone `validate` holds
`.msspack-output.lock` in the resolved annotation directory through the summary
write. If another msspack writer holds the lock, validation stops before tool
lookup and leaves the outputs unchanged. Wait for the writer to finish and
retry the same command. Leave the lock file in place after release. To validate
pairs concurrently, put their annotations in separate directories.

The annotation, FASTA and optional config must be regular files or symlinks to
regular files. Before creating the lock file or directories, `validate`
rejects redirected output directories, linked or special output files, and
outputs that would overwrite the ANN, FASTA or config. This check covers
the lock file, logs, tool results, translated FASTA files, the summary and
both cache records under `logs/.msspack-cache/`. Existing regular tool
outputs can be reused. Each attempt writes the TSV and decision record
in a fresh private directory under `validation/`. Use the paths printed
for that attempt.

`doctor --config` requires a BUSCO executable and usable database directory
when either comparison mode is enabled. The demo config disables DDBJ validation
but inherits `busco.run_cds = true`. Standalone `doctor` can therefore report
BUSCO missing even when the offline demo succeeds. Both BUSCO checks are optional
with both modes disabled or during `run --no-busco` preflight. Without a config,
`doctor` treats BUSCO as optional. It neither runs BUSCO nor verifies lineage contents.

## Submission review

### What stops submission

`run`, `pack` and `organelles` require a complete built-in review of each
candidate ANN and FASTA before publication. A build can reuse a verified TSV
and evaluates decisions again on every run. `validate` requires the same
checks before looking up the official tools. These checks run locally
without Java, including with `--no-validate` or disabled pipeline tools.

**Built-in warnings alone allow a successful command.** Builds publish the
pair with all findings. Standalone validation continues to the official tools.
The CLI and Python functions print counts by code for approved and unresolved
warnings and both report paths to stderr. Review unresolved rows before
submission. You can [record individual decisions](#review-and-retry) at any time.

**Errors stop the command.** A failed review, malformed report, invalid
approval, change to reviewed inputs during the command or failed official
check still blocks the affected output. Correct these errors at source.

- Review must be able to read the annotation and produce a complete report.
  Keep the three to five tab-separated columns unambiguous. Remove any UTF-8
  byte order mark or padding around entry, feature, location and qualifier
  fields. A qualifier continuation needs a name in column four and blank
  columns one through three. Review can recognize padded labels to report
  additional findings, but `ambiguous_annotation_row` always requires correction.
- The ANN needs at least one sequence entry outside `COMMON`. Group each
  sequence's rows together with one name and one local `source` span. For
  WGS use an exact `1..N` span so review can measure the entry. The FASTA needs at least
  one record. Every record needs an identifier and an IUPAC nucleotide
  sequence. A header followed only by `//` fails, even after a valid record.
  Reserve `COMMON` for shared metadata. If it names a contig, rename that
  contig consistently in the sequence and annotation inputs before retrying.
  Diagnostic review still lists warnings for features at those coordinates.
- Review must be able to read each CDS location. A supplied `codon_start`
  must occur once and have value `1`, `2` or `3`. Fix `unreviewed_cds_location`
  and `unreviewed_codon_start` at source. Neither can be approved. A measurable
  short or partial CDS can still be reviewed on its evidence.
- Each `assembly_gap` needs exactly one `estimated_length` of `known` or
  `unknown`. Numbers are invalid. The location must not use `join`, `order`
  or `complement`. An unknown gap needs an exact local point or interval.
  Fuzzy, missing or reversed coordinates prevent length verification.
  Unknown gaps in one ANN must have the same length across all entries and
  each must be under 1000 bp. Known gaps can have different lengths. Review never infers
  a length from a different file or changes the sequence.
- `DATE` is optional. If supplied, use one `DATE` block in `COMMON` with
  one `hold_date`. Supply a real calendar date in eight ASCII digits (`YYYYMMDD`).
  See the [DDBJ MSS file format](https://www.ddbj.nig.ac.jp/ddbj/file-format.html).

On failure, read the error and open the indicated candidate report if
written. Even if review succeeds and tool discovery, validation or publication
then fails, stderr gives the counts and paths to that attempt's TSV and
decision record. Correct the inputs or configuration and rerun. The previous
generation for a failed target remains active. In a combined build the
nuclear pair may already be published. See [recovery](execution-integrity.md#recovering-from-a-failed-run).
The official validation summary records Parser and transChecker only.
If review stopped the command, any older tool results refer to a previous attempt.

### Review and retry

For example, with `project.output_dir = "build/MySubmission"`, run a local
build and inspect both reports at the paths printed on stderr.

```bash
msspack pack --config my_submission.toml --no-validate
```

1. Open `build/MySubmission/final/submission-review.tsv` after a successful
   build. On failure use the reported candidate path under `.msspack-work/`.
   Read each row, including its location and details. For example, fix
   an invalid hold date using the verified release plan. Check any short CDS
   against the underlying evidence. Correct the source data or config and
   repeat the build before considering exceptions. Never edit a cached report.
2. If a warning remains and you have evidence to keep the feature, open the
   adjacent `submission-decisions.toml`. Match its numbered comments to the
   TSV (header is row 1). To record a decision, copy only reviewed ID lines
   into `[project.approvals]` in `my_submission.toml` outside the output tree.
   Replace each empty string with your own reason. For example,
   a reviewer who verified a deliberately different organelle depth could
   record the following, substituting the actual ID and evidence.

   ```toml
   [project.approvals]
   "<exact 64-character ID from this row>" = "Independent read mapping confirms the plastid depth in the assembly log."
   ```

3. Rerun to apply your decisions. Unresolved rows stay pending, even on
   cache hits. Enable the configured official checks when ready.

```bash
msspack pack --config my_submission.toml
```

For combined builds, keep the nuclear decisions and add the reviewed
organelle IDs under the same `[project.approvals]` heading. Use the decision
record under `organelles/final/` for a successful build or the printed
candidate path on failure. Diagnostic `review-submission` provides no decisions.

Each ID covers the exact ANN and FASTA bytes, the nuclear ANN when used
as a companion, all six warning fields and the TSV record number. Identical
rows therefore need separate decisions. Unmatched IDs grant nothing.
Changes to a file can require fresh review of every warning. Supply one
nonblank single-line reason per ID. Duplicate keys, wildcards and code names
are invalid. To revoke a decision, remove the line and rerun. The matching
row returns to pending without changing the ANN or FASTA.

`pack`, `run`, `organelles` and `validate --config` read the config again
on each invocation. To override all configured decisions once, pipe a single
TOML `[approvals]` table to `--review-exceptions-stdin`. An empty table
grants no exceptions. Keep decision files outside managed output, database
and tool directories. Builds reject direct file redirection because their
stages and external programs can write to many locations.

For an existing pair, inspect both reports under `validation/review-*/`.
`validate` can also check a redirected file against all its destinations.
Copy the reviewed IDs and reasons under `[approvals]` in a separate
`reviewed.toml` and retry with
`msspack validate --ann input.ann.txt --fasta input.fasta --review-exceptions-stdin < reviewed.toml`.
Without a config, `validate` has no approvals unless you supply them on stdin.
It always reviews the explicit ANN and FASTA. It does not load a companion
ANN or apply build-specific sample, date or intron settings.

In Python, `run_pipeline`, `run_all`, `prepare_organelles` and
`validate_existing` accept `review_exceptions` as a mapping from exact
IDs to reasons. For example, `review_exceptions=tomllib.loads(text)["approvals"]`
uses the same table as the CLI. Omitting the mapping or passing `None` uses
the configured decisions. An explicit mapping replaces them, so `{}` grants
no exceptions.

The six-column TSV always includes approved findings. The adjacent
`submission-decisions.toml` marks each warning as `approved` with its supplied
reason or `pending` with an empty string. Empty strings are placeholders in
the output and invalid as supplied reasons. Leave those rows out of your
approval table. Errors have no approvable ID. Treat reasons as part of your
output when sharing files. They document
the reviewer's judgment and do not establish DDBJ acceptance.

The demo and `tests/fixtures/minimal_pack/` configs include exact synthetic
decisions under `[project.approvals]`. Their `review.toml` files show the
standard input format for those pairs. The minimal fixture provides
`variant-reviews.txt` and `busco-reviews.toml` for synthetic test variants.
Never use these decisions for a real submission.

The [synthetic pack benchmarks](performance-review.md) supply their own
decisions for the exact pair and findings predicted by each generator
before warmup. The scripts check the published audit after each run.
`benchmark-reviews.toml` in the minimal fixture records the two-gene
expectations for tests only. No benchmark decisions ship in the demo configs.

### Findings for curator review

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
published ANN/FASTA files. The six columns give the warning, entry, feature,
locus tag, location and detail. The table also reports missing WGS coverage,
one-base CDS segments, shared same-strand segments at distinct loci and tRNA
gene/product mismatches. Use these warnings and thresholds for curator review.
Review preserves all submitted data and does not replace Parser/transChecker.

- `short_wgs_entry` flags entries under 1000 bp only when the COMMON
  `DATATYPE` has `type=WGS` and the entry has exactly one `source` with an
  exact `1..N` span. Check the assembly evidence before deciding whether
  to retain a short entry.
- `missing_genome_coverage` uses the same effective Genome Coverage as
  metadata comparison. An entry inherits the `COMMON` value unless it
  supplies its own. An empty or whitespace-only value counts as missing,
  even when it overrides a depth in `COMMON`. The report names `COMMON`
  if all WGS entries lack coverage. Supply a verified depth such as
  `30x` or use `Unknown` when the depth is unknown.
- `short_cds` flags fewer than 93 coding bases. Review sums the spliced
  intervals on either strand, subtracts `codon_start - 1` once and counts
  the terminal stop if present. It does not infer a translation. Check the
  evidence for a true short protein in an apparently complete
  [CDS](https://www.ddbj.nig.ac.jp/ddbj/cds.html). Review partial CDSs
  (fuzzy boundaries or an initial offset) and exceptional CDSs in light
  of their locations and qualifiers.
- `cds_product_review` gives the final [product](https://www.ddbj.nig.ac.jp/ddbj/qualifiers.html#product)
  and reasons to check it, such as a locus or accession identifier, repeated
  domain wording, a vague name or broken punctuation. An `organelle`
  qualifier in COMMON or the entry's `source` suppresses only the check for
  organellar symbols such as `Nad5`. These heuristics never assign or rewrite
  products. Both size and product checks skip CDSs marked `pseudo` or
  `pseudogene`.

For a nonblocking diagnostic of a readable ANN, choose a separate output
path. `review-submission` lists all ANN findings as warnings, including a
missing sequence source or repeated `source` blocks in a sequence or
`COMMON` (`unreviewed_source`). It takes no FASTA and grants no approval.
Findings alone leave the exit status
at zero. File, parsing and option errors still fail.

```bash
msspack review-submission --ann input.ann.txt --output submission-review.tsv
```

### Transcript and intron review

Automatic and standalone reviews use the features that survive in each final
ANN. They leave the annotation unchanged. Within one entry and `locus_tag`,
review compares a single mRNA and CDS on the same strand. It clips the mRNA
exons to the CDS bounds and requires every resulting interval to match a CDS
interval in order. Extra terminal exons are allowed outside those bounds.

- `mrna_cds_exact_match` reports the mRNA when both outer coordinates match.
- `mrna_cds_shared_end` reports the mRNA when only one outer coordinate
  matches. Both checks compare numeric coordinates even if the CDS has a
  partial marker. The detail identifies shared ends and existing mRNA markers.
  On the forward strand, the left (low) end is 5′ and the right (high) end is
  3′. On the reverse strand these are 3′ and 5′ respectively. The marker is
  always `<` at the low end and `>` at the high end. Mark an mRNA end only
  when transcript evidence confirms it is partial. Matching ends alone
  establish neither partiality nor the presence or extent of a UTR.
- `redundant_intron` reports an explicit `intron` spanning exactly the bases
  between consecutive exons of the same local, stranded model. A lone mRNA
  or CDS can also establish the junction. Check for and preserve any unique
  annotation before considering omission.

Review compares explicit `gene` qualifiers and transcript IDs across the
mRNA, CDS and same-strand features at the locus. An `exon` or `intron` must
match a segment or junction of either model exactly. Even an exceptional
intron can supply conflicting evidence, though it cannot trigger
`redundant_intron`.

Review considers an explicit `5'UTR` or `3'UTR` when it exactly matches
whole mRNA exons, whole CDS segments or the portions of mRNA exons on one
side of the CDS. A joined UTR must match consecutive segments in one such
chain. Review ignores fuzzy, opposite-strand or nonmatching exon, intron
and UTR rows.

The `5'UTR` must precede the `3'UTR` in transcript order, at lower
coordinates on the forward strand and higher coordinates on the reverse
strand. Overlapping or reversed labels suppress the structural warnings
even for a lone mRNA with matching IDs. When a CDS is present, each matched
UTR must lie entirely on its named side of the CDS. An exact match to a
coding segment rules out the candidate even for a lone CDS. Review does
not infer missing UTRs or CDS boundaries.

If a matching exon, intron or UTR has multiple `locus_tag` qualifiers,
review skips the candidate even when the tag values are identical. This
rule applies only to named loci where the part matches on the same strand.

A `gene` feature with the same `locus_tag` in the entry can also supply a
gene name or transcript ID. Conflicting names or IDs suppress all three
warnings for that locus. Review ignores missing or blank names and IDs.

Review reads transcript IDs from `transcript_id` qualifiers and notes that
begin with `transcript_id:` or `transcript_id=` after any leading whitespace.
It ignores labels embedded in database references, URLs or other prose.
The converter writes each ID in a separate note. Colons, commas, semicolons
and spaces within the decoded ID are significant. If a transcript ID note
contains a second label, review skips the candidate because that label could
be part of the ID itself. Separate notes with the same ID are unambiguous.

These checks cover local points, ranges, `join(...)` and their outer
`complement(...)` forms in genomic order. They skip ambiguous loci,
exceptional models such as pseudogenes or trans-splicing, remote or
noncollinear intervals and fuzzy internal splice boundaries. They do not
reconstruct GFF relationships or validate general INSDC locations.

### Preparing a reviewed ANN

`prepare-submission` reads a final ANN from any software, one entry at a time.
You can combine [transcript and intron edits](#transcript-and-intron-review),
[CDS product repairs](#repairing-cds-products) and
[selected organelle tRNA genes](#simplifying-an-organelle-trna-gene).
It needs no config, warning TSV or FASTA. Choose at least one edit
and an unused output path outside `final/`. Existing files and links, including
dangling links, are refused. The new ANN is published only after all entries
and explicit requests pass. Both `prepare-submission` and `prepare-update`
review the resulting ANN and print warning counts by code to stderr without
creating a sidecar. These intermediate edits can proceed even when findings
would block submission. Neither editing nor diagnostic review approves any
finding. Run `review-submission` on the result for details.

Use a headerless, tab-separated ANN with three to five columns, encoded as
UTF-8 without a byte order mark (BOM). An optional initial `COMMON` holds
metadata. Keep each sequence's rows together with one `source` at `1..N`
before biological features. Metadata such as `TOPOLOGY` may precede the
source. Qualifier continuations need a qualifier name and blank entry,
feature and location columns.

For transcript edits, each participating mRNA and CDS must fit within that entry's `1..N`. If
`codon_start` is present on a model, it must occur once with value `1`, `2`
or `3`. Both redundancy options leave the locus unchanged if either check
fails. Explicitly requesting a partial end there stops the command without
publishing an ANN. These checks apply only to the models used for edits.

- `--omit-redundant-introns` removes an explicit intron only when its sole
  qualifier is one `locus_tag` and it exactly matches a junction of a surviving
  mRNA or CDS. Unmatched introns, additional evidence and introns supported
  only by a `misc_feature` stay in the ANN.
- Use `--omit-all-introns` only when a curator requests removal of every
  standalone `intron` block, regardless of model support. **All intron
  qualifiers are lost in the copy**, including unique notes and evidence.
  This option and `--omit-redundant-introns` are mutually exclusive. It leaves
  mRNA and CDS joins intact and makes no model corrections or source GFF edits.
- `--omit-redundant-mrna` removes an unmarked mRNA only if its same-locus CDS
  has identical ordered, stranded exons and preserves every mRNA qualifier
  and value. An mRNA with a `product` qualifier always stays, even when the CDS
  has the same product. CDS partial markers stay on the CDS.
- Repeat `--mark-mrna-partial ENTRY LOCUS END` for exact entry names and
  `locus_tag` values. Use `5`, `3` or `both` only when evidence confirms
  partiality at those biological ends. Each must match the CDS boundary of
  one unambiguous pair. On `complement(...)`, including joined exons, 5′ is
  high (`>`) and 3′ is low (`<`). On the forward strand 5′ is low (`<`) and
  3′ is high (`>`). Existing markers stay in place. A selected mRNA takes
  priority over omission. Unsupported locations, singleton terminal exons
  at requested ends and unmatched selections abort the edit.

For example, if evidence confirms a partial 5′ end at `Gene_001` on `ctg1`,
combine that selection with the desired omissions. Inspect the diff and
repeat review before running DDBJ validation with the original matching FASTA.

```bash
msspack prepare-submission --ann input.ann.txt --output revised.ann.txt \
  --omit-redundant-introns --omit-redundant-mrna --mark-mrna-partial ctg1 Gene_001 5
diff -u input.ann.txt revised.ann.txt
msspack review-submission --ann revised.ann.txt --output revised-review.tsv
msspack validate --ann revised.ann.txt --fasta input.fasta
```

The summary counts explicit introns removed and kept (`omitted_introns`,
`retained_introns`), mRNA blocks removed (`omitted_mrnas`) and newly inserted
markers (`marked_mrna_ends`). Repeating an existing mark adds zero. These
transcript and intron edits leave entry names, sequences, CDS blocks, products,
gaps and metadata unchanged. No UTRs are inferred.

### Repairing CDS products

To prepare a new copy with selected wording fixes, use the following commands.
Add `--omit-all-introns` to the first command only if the curator also requested
the omissions described above.

```bash
msspack prepare-submission --ann input.ann.txt --output prepared.ann.txt --fix-cds-products
diff -u input.ann.txt prepared.ann.txt
msspack review-submission --ann prepared.ann.txt --output prepared-review.tsv
msspack validate --ann prepared.ann.txt --fasta input.fasta
```

`--fix-cds-products` edits only the value of a single `product` on a CDS.
It skips `pseudo` and `pseudogene` features and CDSs with missing or repeated
products. The summary adds `fixed_cds_products`, counting each changed product
once. Both `fix_cds_products` and `omit_all_introns` default to `False` in
`prepare_submission`.

The repair looks for standalone identifiers, ignoring case. It recognizes
Arabidopsis loci (`At`, chromosome 1–5, M or C, `g`, five digits) and rice
loci (optional `LOC_`, `Os`, two digits, `g`, seven digits) at the start or
end of a name, including slash-separated locus groups. It also recognizes
terminal `SELMODRAFT_` and `RCOM_` labels with at least five digits.
A terminal label can be in parentheses or brackets. An attached `-like`
leaves with the ID. Other identifier-like symbols stay for review.

A specific name must still match a [complete supported description](../src/msspack/submission_products.py)
after removing the ID. This includes selected enzymes, transporters, families,
subunits and domains. The repair preserves the spelling of the retained name,
similarity terms, member numbers and recognized labels such as a single
isoform, extent or localization. It can also remove a repeated generic ending
after a plant ID when that ending matches the retained name.

The fallback `hypothetical protein` requires an ID and a wholly generic
remainder. It accepts `domain`, `family` or `superfamily` on either side of
`protein`, a terminus such as `(N-terminal fragment)`, and nonconflicting
modifiers such as `conserved`, `putative` and `partial` in either order.
Simple isoform indices (a letter, a number, a Roman numeral, or an A or X
followed by digits) can disappear with the generic wording. A designation
such as `isoform Nad5` or `isoform (AtABC1)` keeps the entire product and its
review warnings unchanged.

| Original product | Product in the new ANN |
| --- | --- |
| `putative partial At1g12345-like domain-containing protein` | `hypothetical protein` |
| `at1g12345/AtABC1, LRR domain-containing protein` | `AtABC1, LRR domain-containing protein` |
| `ATP synthase beta subunit 1-like protein (RCOM_1234567)` | `ATP synthase beta subunit 1-like protein` |
| `leucine-rich repeat domain-containing protein domain-containing protein (RCOM_1234567)` | `leucine-rich repeat domain-containing protein` |
| `BTB/POZ-like domain-containing protein (SELMODRAFT_123456)` | `BTB/POZ-like domain protein` |
| `ABC-like domain-containing protein isoform (X1)` | `ABC-like domain protein isoform (X1)` |

Domain edits shorten adjacent repetitions and remove only `-containing`
from `-like domain-containing protein`. For example, `putative domain-containing protein domain-containing protein`
becomes `putative domain-containing protein`. A single member number stays
in place. Without an ID, the repair also accepts a named repeat, selected
qualified symbols and the domain nouns `nodulin`, `malectin`, `cyclin` and `capsid`.
An adjective ending such as `-rich` or `-derived` alone is insufficient. For example,
`retrotransposon-derived protein PEG10, N-terminal capsid-like domain-containing protein`
becomes `retrotransposon-derived protein PEG10, N-terminal capsid-like domain protein`.
The protein designation and terminus stay intact. These wording rules
never authorize removal of an ID.

Review covers more cases than repair. An unfamiliar family designation or a
possible target such as `binds kinase domain-containing protein At1g12345`
keeps its warning because the ID may carry biological meaning. After
`kinase-like` or `ATP synthase beta subunit-like`, the ID may be the noun
being described. The repair requires a complete name such as
`ATP synthase beta subunit-like protein` before removing a terminal ID.
An isoform alone cannot name a domain. Alternatives such as `isoform (X1/X2)`
and competing descriptions such as
`intracellular ABC-like domain-containing protein, extracellular` also stay
unchanged. Organellar symbols such as `PsbP` and `Nad5` alone trigger no edits.
Verify each change against the evidence. Preparation runs only the built-in
review and grants no approvals. Run the official checks separately with the
matching FASTA.

### Simplifying an organelle tRNA gene

Use `--simplify-trna-gene ENTRY LOCUS ORIGINAL_GENE` only after verifying the
gene and product against the annotation evidence and confirming with the
curator that the suffix should be removed. An `organelle_trna_gene_suffix`
warning alone is insufficient. For example, if both changes are confirmed,
this writes a new ANN with `trnH` and `trnfM` at the two selected loci
without rebuilding the submission.

```bash
msspack review-submission --ann organelles.ann.txt --output before.tsv
msspack prepare-submission --ann organelles.ann.txt --output revised.ann.txt \
  --simplify-trna-gene cp T1 trnH-GUG --simplify-trna-gene mt T2 trnfM-CAU
diff -u organelles.ann.txt revised.ann.txt
msspack review-submission --ann revised.ann.txt --output after.tsv
```

Repeat the flag once per locus. Copy all three values exactly from the final
ANN. The following constraints apply only to the selections.

- Use a sequence entry name without whitespace. The entry must have one
  local `source` at `1..N` with a single explicit
  `organelle` of `mitochondrion`, `plastid` or `plastid:chloroplast`. A value
  inherited from `COMMON` is insufficient.
- The tRNA must have exactly one each of `locus_tag`, `gene` and `product`.
  The tag must be unique within the entry and use only ASCII letters, digits,
  underscores, dots or hyphens. Only `note` may appear in addition, once or
  repeatedly. A separate `anticodon`, `exception` or any other qualifier
  prevents the edit.
- Verify every note yourself, including text such as `plastid-derived` or
  references to the old gene. The command preserves each note byte for byte.
  It never uses notes to select a tRNA or interpret its biology.
- Use exact local points, ranges or `join(...)` intervals in genomic order,
  optionally inside `complement(...)`. The tRNA must fit within the source.
  Partial ends and `order(...)` are unsupported on the selected tRNA.
- Check other `gene` features and all features carrying `gene` or
  `gene_synonym` in the entry. An unresolved location blocks the edit.
  For local locations, including `order(...)`, the command checks each
  part on the tRNA strand against the full tRNA span, including introns.
  It allows for the reach of partial ends, including mRNA markers requested
  in the same command.
- A possible overlap blocks the edit unless the other feature has a single
  different tag, at least one exact outer boundary that differs and no
  matching gene name or synonym. This protects untagged features and linked
  exons or introns even if they have their own tags. The comparison ignores
  surrounding whitespace on other names and checks both current and proposed
  names before editing. For example, `trnH-GUG` and `trnH-GTG` can both
  become `trnH` at separate loci in either request order. They cannot both
  change if their spans overlap on the same strand.
- The original gene must be `trn` plus a recognized uppercase amino-acid
  letter or `fM`, followed by a hyphen and three uppercase RNA or DNA bases.
  The product must name the same amino acid in canonical form, such as
  `tRNA-His` or `tRNA-Met`.

Each selection removes only the literal hyphen and triplet from that gene.
The command neither predicts genes nor derives amino acids from anticodons.
It leaves products, anticodons and sequence data unchanged. The summary adds
`simplified_trna_genes`. Duplicate, missing, ambiguous, unsupported or stale
selections abort the whole command without creating an ANN.

Inspect the diff and review results, then validate with the original matching
FASTA. For a gene or product correction, or a change that should persist
across rebuilds, set `[organelles.trna_overrides]` for the verified input
locus tag as described in the [organelle guide](organelles.md#inputs) and rebuild.

### Metadata and organelle review

Use `--companion-ann` only when you have verified that the files describe the
same assembly. For example, to check two parts of a submission against a
verified isolate, set `verified_isolate` to the BioSample value and run

```bash
msspack review-submission --ann input.ann.txt --companion-ann companion.ann.txt \
  --expected-isolate "$verified_isolate" --output paired-review.tsv
```

Both files receive the full review independently. The detail column identifies
`primary` and `companion`, even when entry names coincide. Choose a TSV path
separate from both inputs.

In a combined build, the organelle review compares the organelle ANN with
the actual published nuclear ANN. With standalone `organelles`, pass
`--nuclear-annotation FILE` for that comparison and the locus-tag collision
check. No command guesses a companion path. The organelle TSV includes
`companion_*_mismatch` rows, with organelles as primary, without repeating
the nuclear feature warnings. Build reviews also check nonempty
`sample.strain`, `sample.isolate` and `submission.hold_date` against the
generated entries. A valid date or sample value that differs from an
expectation generates a warning. Verify the value before submission.
Review cannot infer a missing BioSample, its attributes or the intended release date.

The metadata checks support an optional initial `COMMON` with at most one
shared `source`, followed by grouped sequence entries with one `source`
each. Each entry inherits fields from `COMMON` and overrides only the fields
it supplies. Use one Genome-Assembly-Data comment per level. Give each
reviewed source or assembly field, `tagset_id` and `DATATYPE/type` only once
per block. Mandatory review stops if the layout makes these values ambiguous,
including in an explicit nuclear ANN. A diagnostic comparison can still
show findings for the single-source entries in an incomplete file.

Review compares each field across all single-source entries in one ANN,
including different organelle types in a single MISC file. It keeps the first
entry for each distinct effective value, including `<missing>`. With a
companion, it also compares the two files' sets of values for each field
without matching entry names or organelle labels. Check the evidence for
each difference. Two organelles may have different sequencing depths.

- Check Assembly Name, Genome Coverage and Sequencing Technology in
  `ST_COMMENT` with `tagset_id=Genome-Assembly-Data` in `COMMON` or an entry.
  Review also recognizes Genome Coverage in an untagged `ST_COMMENT`.
  It ignores other tag sets and Assembly Method. Verify differences against assembly
  records before correcting `assembly_name`, `genome_coverage` or
  `sequencing_technology` in `[st_comment]` or the relevant
  `[organelles.st_comment]`.
- Check `strain` and `isolate` separately across all sources. Set each applicable
  field in `[sample]` from the verified BioSample. A strain alone is valid.
  Use `--expected-strain VALUE` or `--expected-isolate VALUE` to flag a missing
  or different value even if the files agree.
- The `COMMON` feature `DATE` and its `hold_date` are optional. Check
  `submission.hold_date` against the release plan. Omit it for immediate
  release or use `--expected-hold-date YYYYMMDD` to check a verified hold.
  All three expectation options work with one or both files.
- For an organelle source with a valueless `TOPOLOGY` qualifier `circular`,
  review any `ff_definition` containing “draft”. Circularity alone does not
  establish completeness. Check the evidence before editing the sequence's
  `ff_definition` in the corresponding `[[organelles]]` table.
- An organelle tRNA gene such as `trnH-GUG` or `trnfM-CAU` triggers a suffix
  warning independently of a gene/product mismatch. Check the evidence and
  curator guidance before [removing a suffix](#simplifying-an-organelle-trna-gene)
  or correcting the verified gene and product in `[organelles.trna_overrides]`.

After any approved configuration changes, rebuild and review the new files.

### Other submission adjustments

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

`msspack pack --config my_submission.toml --gzip` adds `.ann.txt.gz` and
`.fasta.gz` copies in `final/` and, when configured, `organelles/final/`.
Use a direct `project.output_dir` path without symlinks. Built-in review,
Parser and transChecker still use the plain files. The command prints the two
plain nuclear paths first, then the gzip paths. Find `annotation_gz` and
`fasta_gz` under `outputs` and, when applicable, `organelles` in
`build-manifest.json`. Run `msspack report --config my_submission.toml` to
refresh the download links.
A successful `pack` without `--gzip` or `run` publishes only the plain pair
for each submission it builds.

Paths below are relative to `project.output_dir`:

| Path | Contents |
| --- | --- |
| `final/<sample.locus_tag>.ann.txt` | Headerless, five-column MSS annotation: entry, feature, location, qualifier, value; blank cells continue the current entry/feature |
| `final/<sample.locus_tag>.fasta` | MSS nucleotide sequences with `//` after each entry, not plain FASTA for arbitrary downstream tools |
| `final/ddbj-validation-summary.json` | Published validation status and individual tool checks. Disabled validation records `not_run` |
| `final/submission-review.tsv` | Full built-in review, including approved warnings |
| `final/submission-decisions.toml` | Pending IDs and approved IDs with reasons, linked to TSV rows |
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
