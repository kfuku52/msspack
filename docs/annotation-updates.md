# Annotation-only updates of existing entries

For an existing assembly whose sequence must stay unchanged, use already prepared
MSS files with `prepare-update`. This command does not rerun trimming, gap
normalization, CDS adjustment, or protein-ID assignment. Supply a tab-separated
mapping verified against the public records, with this exact header and column order:

```text
entry	accession	submitter_seqid
scaffold1	BAAGII010000001	scaffold1
```

The row above illustrates the format; provide the complete verified mapping for
your own dataset. Do not infer accession correspondence from row order alone.

Use UTF-8 and separate fields with tabs. Double-quoted fields, CRLF line endings
and a final row without a newline are supported. Identifiers must be nonempty
and contain no whitespace or nonprinting characters. TSV errors name the
file and give the physical line when known. UTF-8 decoding can read ahead, so
decoding errors omit the line number.

```bash
msspack prepare-update --ann original.ann.txt --fasta original.fasta \
  --mapping entries.tsv --output-dir update
msspack validate --ann update/update.ann.txt --fasta update/update.fasta
```

All four `prepare-update` paths accept a leading `~/` even inside quotes.
Relative paths start in the working directory. Use `./~literal` for a name
that starts with a literal tilde.

`prepare-update` runs the [built-in review](usage.md#submission-review) on
the renamed ANN and prints warning counts. Findings allow further edits.
For individual rows, run
`msspack review-submission --ann update/update.ann.txt --output update-review.tsv`
with a new TSV path. Check the renamed entries and correct the source before
preparing another copy in an unused directory.

Install the DDBJ tools before the `validate` step. It first enforces the
built-in checks and writes `update/validation/review-*/submission-review.tsv`. Invalid
gap or hold-date data and empty or unreadable submissions stop the command
before tool lookup. Correct every warning or [document a reviewed
exception](usage.md#review-and-retry) for the renamed pair and pass
`--review-exceptions-stdin < reviewed.toml` to `validate`. Preparation grants no
approval. After review passes, `validate` requests both tools even
if pipeline validation is disabled. `--config your_config.toml` supplies
Java/cache settings and any `[project.approvals]` for the exact renamed pair.
An explicit stdin table replaces those approvals for this invocation.
See [validation behavior](usage.md#external-tools-and-validation).

The command writes a new directory with `update.ann.txt`, `update.fasta`, and
`update-manifest.json`. It renames annotation entries and FASTA headers together,
sets explicit original `submitter_seqid` values, and preserves sequence bases,
CDS locations, locus tags, and existing `protein_id` qualifiers. Each output FASTA entry ends with `//`, including when the input omitted the terminator. The manifest
records per-sequence lengths/SHA-256 values and feature counts. Mapping rows must
be unique and match both input files exactly. Conflicting source identifiers are
rejected. Input files are never overwritten.

Choose an unused output name. The command checks for existing files, directories
and symlinks (including dangling links) before reading inputs and again before
renaming the staged directory. Failed checks publish no files. Avoid concurrent
writers because another process can still create the destination between the
last check and the rename.

Before updating, expand any `@@[entry]@@` values in `COMMON` into individual
entries using the original entry names. These macros are rejected because leaving
them in `COMMON` would change their meaning after accession renaming. Move a
COMMON `submitter_seqid` qualifier into each entry's source feature as well.

Exon and, by default, UTR blocks are removed only when a same-locus mRNA represents
their location on the same strand. Unrepresented blocks are retained and counted
for review. Use `--retain-utr-features` to keep independent UTR annotations.
The command does not verify the mapping against DDBJ, infer protein-ID inheritance,
or run official validation. Verify the mapping and sequence identity against the
published assembly, review the manifest, and run Parser/transChecker before use.
For annotation-only updates, arrange email/SFTP delivery with DDBJ-Update/MSS rather
than assuming a new MSS form is required. No files are uploaded by this command.
