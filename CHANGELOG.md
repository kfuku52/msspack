# Changelog

## Unreleased

## 0.8.32 - 2026-12-29

- Add `prepare-submission --fix-cds-products` to remove recognized foreign
  locus identifiers and repair repeated or awkward domain wording in a new ANN.
- Add `prepare-submission --omit-all-introns` for curator-requested omission
  of every standalone intron and its qualifiers, including unmatched introns.
- Let `validate --review-trans-splicing-overlaps` use the organelle workflow's
  guarded JP0082 review for existing MSS files. Strict validation remains the
  default and reviewed warnings remain visible.

## 0.8.31 - 2026-12-29

- Add `pack --gzip` to publish `.ann.txt.gz` and `.fasta.gz` copies beside each
  plain submission pair. Built-in review and DDBJ validation use the plain files.
- Write gzip when `internal fasta-to-mss --output` names a `.gz` file.

## 0.8.30 - 2026-12-29

- Fix a Ruff 0.11.0 UP038 warning in DDBJ metadata validation.

## 0.8.29 - 2026-12-29

- Read the bundled demo configuration from the imported package so the
  benchmark approval test also works with an installed wheel.
- Ignore DDBJ tool installations whose metadata exceeds 64 levels of JSON
  objects and arrays, even when the platform's decoder accepts deeper nesting.

## 0.8.28 - 2026-12-29

- Expand submission review to cover WGS entries, gaps, CDS lengths and products,
  transcript and intron evidence, organelle annotations and paired ANN metadata.
- Require built-in review before publication and standalone validation, including
  on cache hits and with official tools disabled. Built-in warnings allow local
  output and validation. Report approved and unresolved counts by code and
  keep the full TSV and decision record with each pair. Unapproved warnings
  stay pending. Optional approvals require exact IDs and reasons in the
  config or on standard input. Errors still block the affected output.
- Speed up review of spliced models, recurring products, wrapped FASTA and
  large decision records while retaining finding IDs and warning order.
- Add opt-in transcript and organelle tRNA edits to a new ANN. Review the
  results of both preparation commands without blocking further corrections.

## 0.8.27 - 2026-12-27

- Defer pipeline imports at CLI startup and show the offline demo in `--help`.
  `doctor` now flags unwritable output paths and damaged manifests.
- Check locks and detect config changes before writing project outputs.
  Preserve reusable stage results when a forced rebuild stops early.
- Keep completed validation results and distinguish failed checks from
  checks that never ran.
- Check database manifests before overwriting them and keep previous tool
  installations recoverable during updates.
- Show stage timings in mobile-friendly HTML reports and keep local links
  working when a project moves.
- Isolate benchmark cleanup and summaries from project files. Strengthen
  distribution checks and verify in CI that tests import `msspack` from the
  installed wheel or unpacked sdist without falling back to the source checkout.

## 0.8.26 - 2026-12-26

- Add a square project logo for software listings.

## 0.8.25 - 2026-12-10

- Consolidate linked, gap-disrupted coding models consistently during MSS
  generation and submission review.

## 0.8.24 - 2026-12-09

- Report short CDS introns and shared introns at distinct loci in the submission
  review. A short intron alone no longer sets `artificial_location`.

## 0.8.23 - 2026-12-02

- Make circular gene map coordinates compatible with the minimum supported
  mypy version (1.19.1).

## 0.8.22 - 2026-12-02

- Add circular gene maps to organelle and project reports. The maps show
  annotated genes by strand and mark inverted repeats. Each map is available
  as an SVG and a 7.2-inch-wide PDF.

## 0.8.21 - 2026-12-02

- Scope BUSCO staging cleanup to the locked project and protect live or
  unreachable owners of shared database locks. Preserve input data during
  repository and benchmark cleanup.
- Validate declared CDD volumes and fingerprint local search resources and
  tools by stage. Isolate concurrent DB overrides and simplify configuration
  defaults without changing the bundled configurations.
- Preserve organelle GFF source qualifiers and explicit parent associations.
  Record the outcome and active generation for each submission and the database
  resource snapshot in the project build manifest.
- Reduce memory used for nuclear locus-tag checks. Fix FASTA terminators in
  annotation updates, CDS validation counts, and stale optional plot files.
- Remove unused internal helpers for FASTA/GFF, rendering, metrics, and tool
  setup. Standalone BUSCO comparisons preserve the published submission.

## 0.8.20 - 2026-11-30

- Dependabot dependency update (automated metadata).

## 0.8.19 - 2026-11-19

- Write advisory submission reviews for coverage, CDS locations and lengths,
  and tRNA gene/product mismatches. Review existing MSS annotations with
  `msspack review-submission`.
- Support reviewed paired contig exclusion, locus-tag numbering prefixes,
  and optional omission of mRNAs fully represented by a single CDS. Accept
  unknown sequencing depth and normalize product names with stray spaces.
- Configure organelle-specific assembly comments, sequence titles, exon and
  intron omission, and reviewed tRNA qualifier overrides with a feature audit.
- Index organelle genes by locus tag and reuse parent associations during
  MSS rendering.

## 0.8.18 - 2026-11-04

- Keep organelle input and assessment helpers compatible with minimum-supported
  mypy 1.19 by separating parent IDs, feature records, chart functions and CSV
  writers, and declaring the validated HTML text types.

## 0.8.17 - 2026-11-03

- Accept externally annotated organelle GenBank or FASTA/GFF inputs and prepare
  a separate MISC submission alongside nuclear WGS files, with sequence/feature
  audits, locus-tag collision checks and atomic publication. Annotation tools
  remain external; msspack does not predict organelle genes or RNA editing.
- Stack organelle CDS/RNA gene-flow panels below the nuclear flow, and import
  external functional classes, reference-gene recovery and per-CDS Swiss-Prot
  evidence without changing supplied gene models or product names.
- Account explicitly for supplied exception translations omitted by transChecker,
  checking exact coverage of the remaining CDS. Retain reviewed JP0082 warnings
  only for declared trans-splicing models with disjoint genomic intervals;
  ordinary validation remains strict.

## 0.8.16 - 2026-10-26

- Consolidate configuration tests at the TOML loading boundary and remove
  duplicate internal validation and cache tests, retaining input-integrity,
  mutation, and persisted-data regressions.

## 0.8.15 - 2026-10-15

- Keep the optimized hierarchy validator compatible with minimum-supported
  mypy 1.19 by using separate names for parent IDs and parent feature rows.

## 0.8.14 - 2026-10-15

- Stream gap-normalized FASTA contigs instead of retaining the entire assembly;
  retain original bytes when no edits are needed and reread an unchanged prefix
  only when the first edit occurs later in the input.
- Count internal stops with cached genetic-code patterns and reuse parsed GFF
  metadata/models for containment, annotation tables, and padding updates.
- Index transcript coverage once for exon/UTR rendering, cache product-name
  transformations within each consistency audit, and propagate descendant
  removals through a parent graph while preserving shared-parent policies.
- Reuse gene counts, verified implementation fingerprints, and prepared plots
  instead of recomputing them; preserve cache mutation detection and standalone
  report refresh behavior.
- Add offline performance workloads and regressions for streaming, alternate
  genetic codes, mixed strands, deep/shared hierarchies, and cache integrity.

## 0.8.13 - 2026-10-15

- Index gap-normalization edits and cumulative offsets once per sequence, then
  remap GFF boundaries with binary search while preserving clipping semantics.
- Index assembly gaps once per contig so MSS exon/CDS rendering checks only
  overlapping gaps.
- Avoid redundant GFF3 attribute decoding and reuse parsed attributes during
  coordinate deduplication without weakening validation or escaped list handling.
- Add reproducible offline sequence benchmarks, performance review results, and
  regressions for gap boundaries, both strands, and escaped attributes.

## 0.8.12 - 2026-10-13

- Notify the central Dependabot controller after prepared updates finish CI.

## 0.8.11 - 2026-10-06

- Join explicitly labelled CDS replacement fragments into one misc_feature per
  transcript, preserving coding locations, strand, locus tag, replacement and
  partial notes, transcript ID, and product names as notes.
- Preserve independent misc_feature records and shared replacement fragments
  across isoforms; let root transcripts own coordinate-sorted child features.
- Add regressions for both strands, root transcripts, single fragments,
  independent regions, and distinct or shared isoform fragments.

## 0.8.10 - 2026-10-02

- Keep gene-direct CDS adjustment compatible with the minimum supported mypy
  version by separating text-line and feature-row variables.

## 0.8.9 - 2026-10-02

- Keep distinct gene-direct CDS IDs independent during extraction, frame and
  padding adjustment, and functional annotation; retain joined repeated IDs and
  count their parent gene once in plots and CDS-to-misc conversion summaries.
- Apply padding updates to percent-decoded IDs containing commas.
- Restrict locus-tag padding to identifier attributes and references, preserving
  sequence IDs, free-text metadata, comments, and embedded FASTA.
- Exclude stale or skipped BUSCO results from plots, reports, and taxonomy
  inference while retaining historical summaries and recording input hashes.
- Extract BUSCO input CDS from repaired GFF attributes and translate protein-mode
  inputs with the configured genetic code, strand, and initial phase.
- Detect complete Pfam indexes in the current content-addressed builder layout.
- Add regressions for these cases, including cache mode/visibility changes and
  full runs with multiple gene-direct protein annotations.

## 0.8.8 - 2026-09-30

- Reject path-valued locus-tag prefixes before creating outputs, preventing writes
  outside the submission directory.
- Preserve exonless UTRs during frame and padding adjustments and use declared
  transcript coordinates for row-order-independent isoform selection.
- Join gene-direct and parentless discontinuous CDS rows into one feature and
  apply the configured gap policy consistently across CDS representations.
- Verify CDD data-version contents and provenance before reuse and rebuild
  corrupt versions under the database lock.
- Retain coding mRNA features even when their exon coverage matches the CDS,
  while continuing to omit redundant independent exon/UTR rows.
- Preserve feature boundaries within normalized N gaps, retain fully gap-covered
  segments, and apply the configured MSS gap policy when any segment overlaps a gap.
- Apply initial CDS phase during coordinate-duplicate ranking and trim incomplete
  terminal codons across short CDS segments with matching exon updates.
- Correct minus-strand padding for parentless transcripts, retain their functional
  annotations and gene-direct CDS products, and count the same gene models across
  pipeline stages so full runs, plots, and reports complete without negative counts.
- Add strand/phase, gap, annotation, and full-workflow regressions for these cases.

## 0.8.7 - 2026-09-22

- Parse MSS feature and qualifier columns explicitly during CDS postprocessing,
  preventing notes or entry names from selecting the wrong feature and handling
  qualifiers on feature headers correctly.
- Relocate published JSON paths after decoding JSON, preserving escaped and
  non-ASCII paths, unrelated strings, and sibling directories. Rebuild legacy
  publication generations once to repair previously misdirected paths.
- Reject duplicate or empty FASTA inputs and missing GFF sequence IDs in direct
  MSS conversion without replacing an existing annotation file.
- Add regressions for these failures, generation reuse, and preservation of
  published submissions after invalid inputs.

## 0.8.6 - 2026-09-22

- Share scalar type validation between top-level and nested configuration fields,
  preserving finite-value checks, boolean rejection, and diagnostic messages.
- Add regression coverage for accepted types, exact errors, and unknown-key
  precedence across functional annotation configuration tables.

## 0.8.5 - 2026-09-22

- Allow both BUSCO comparison modes to be disabled in project configuration;
  require an enabled mode only for explicit BUSCO execution after CLI overrides.
- Make doctor require the BUSCO executable and database directory when a configured
  run enables BUSCO, while preserving the run --no-busco preflight override.
- Replace the mocked disabled-BUSCO workflow regression with real config/CLI
  coverage and verify doctor/run agreement for missing BUSCO resources.

## 0.8.4 - 2026-09-22

- Correct quick-start working-directory handling and distinguish starter values
  from omission defaults; document configuration precedence and runtime tools.
- Document input IDs, transcript selection, output formats, validation behavior,
  and cache reuse; record unresolved BUSCO configuration/diagnostic discrepancies.

## 0.8.3 - 2026-09-22

- Centralize contributor checks, distinguish offline smoke tests from external and
  real-data regressions, and document environment/version prerequisites.
- Add repository-specific agent entry points and a focused change-verification
  skill using existing fixtures; clarify push versus tagged-release checks.

## 0.8.2 - 2026-09-22

- Preserve shared GFF3 descendants and escaped parent identifiers; emit root coding
  transcripts once and handle their CDS phase consistently on both strands.
- Share order-independent transcript extraction between padding and functional
  annotation, rejecting empty sequences after normalization.
- Stage submission files and validation before publishing complete generations;
  serialize writers to the same output directory and retain failed-run diagnostics.
- Verify reused database objects and DIAMOND/Pfam indexes; include implementation
  and executable fingerprints in cache validation.
- Reject non-finite thresholds and unsafe COMMON entry macros during updates;
  repair supported GFF attributes before strict preflight and gap normalization.
- Add biological, failure-injection, and concurrency regressions plus macOS wheel
  coverage, and avoid duplicate branch push/PR CI runs.

## 0.8.1 - 2026-09-22

- Remove redundant test scenarios and styling snapshots; consolidate configuration,
  CLI, installation, validation, and cache checks around observable outcomes.
- Exercise plot/report CLI commands on the bundled demo and use real validation
  job scheduling in tests; replace sleep-based parallel dispatch checks with a barrier.

## 0.8.0 - 2026-09-08

- Omit exon features represented by mRNA locations and make independent UTR
  output opt-in with `pipeline.retain_utr_features`; retain transcript locations.
- Add `prepare-update` for verified entry/accession/submitter_seqid mappings on
  existing MSS file pairs, preserving sequence bases and existing protein IDs,
  with explicit validation requirements and a local update manifest.
- Preserve GFF3 mRNA database cross-references as notes because DDBJ Parser
  rejects the `db_xref` qualifier on mRNA features.
- Keep the CLI version regression test synchronized with the package version.
- Render optional BioSample-aligned `tissue_type` and `isolation_source` qualifiers on
  every MSS source feature, and validate Genome Coverage while normalizing its suffix
  to the DDBJ-preferred lowercase `x`.
- Allow immediate-release MSS submissions by omitting `submission.hold_date`, which
  removes the `DATE/hold_date` row while keeping a valid `COMMON` header.
- Make HTML reports use the newest available validation summary after a standalone
  `msspack validate` run, matching the Sankey and validation artifacts.
- Label the Sankey output as final genes rather than final CDS, because the gene-flow
  total also includes non-coding gene models in mixed GFF3 annotations.

## 0.7.5 - 2026-08-06

- Install the minimum supported ReportLab version in the minimum-runtime CI job.

## 0.7.4 - 2026-08-06

- Record structured DDBJ Parser and transChecker results, including tool versions,
  diagnostics, translated FASTA record counts, and failure state, and show the
  results in the pipeline Sankey and HTML report.
- Use the newest validation summary from either a full pack run or explicit
  `msspack validate`, including its current logs and translated FASTA links.
- Require transChecker AA and nucleotide record counts to match the final annotation's
  CDS count, preserve skipped-tool state after sequential failures, and reject
  contradictory validation summary JSON.
- Embed subsetted Bitstream Vera fonts in generated PDFs so chart text renders
  consistently across Poppler, Ghostscript, and platform PDF viewers.
- Materialize whitespace-free CDD database aliases with file links or copies so
  RPS-BLAST can memory-map databases stored in cloud-synchronized paths.
- Apply Python's safe tar extraction filter when installing DDBJ tools on Python
  3.12+, preserving Python 3.11 support and avoiding the Python 3.14 behavior change.

## 0.7.3 - 2026-07-31

- Map functional-annotation evidence back to source GFF gene IDs when custom
  submission locus tags are used, so pipeline Sankey plots can reconcile gene
  events with annotation and consistency groups.
- Improve Sankey and event-count label placement for large unchanged groups
  and long event descriptions.

## 0.7.2 - 2026-07-30

- Accept ISO 8601 collection-date intervals in addition to single dates, and reject
  ranges whose start is later than their end.
- Calculate intron sizes directly from adjacent CDS coordinates so one-base CDS
  segments are converted without location-string parsing failures.

## 0.7.1 - 2026-07-29

- Treat BUSCO raw output as temporary: remove it after a summary is durably cached,
  retain it when BUSCO or summary parsing fails, and clean up raw output left by
  successful cached runs.
- Stop recording temporary BUSCO raw and short-summary paths in durable summary JSON
  while continuing to read summaries written by earlier releases.

## 0.7.0 - 2026-07-28

- Add genome-browser-style coordinate-duplicate gene-model plots in TSV, SVG, and
  multipage PDF formats, show the first 50 removals by default, and expose a
  configurable plot limit in pipeline reports and manifests.
- Select exact-coordinate duplicate genes from the input GFF3 and reference FASTA
  using translated-CDS validity, internal stops, start/stop completeness, ambiguous
  amino acids, CDS length, intron count, and stable input-order tie breaking.
- Record kept and removed transcripts, selection evidence, splice motifs, decision
  reasons, and low-confidence flags in a backward-compatible duplicate audit map;
  retain legacy `first` and opt-out `keep_all` policies.

## 0.6.0 - 2026-07-24

- Add `msspack run` for the complete BUSCO-to-report workflow, project-local
  `msspack_db` storage with an absolute shared-root override, database readiness
  reporting, and amalgkit-style heartbeat locks for concurrent downloads and index
  builds.
- Harden shared-database concurrency and recovery: validate lock timing relationships,
  serialize online BUSCO auto-lineage selection, require complete lineage markers,
  retain immutable content-addressed CDD versions, validate writable database roots,
  protect broad `--force-compute` targets, and record failed all-stage runs explicitly.
- Add `msspack demo` with a compact pseudonymized genome/GFF fixture, deliberately
  invalid submission metadata, deterministic pipeline-event coverage, and an optional
  offline local-reference DIAMOND configuration.
- Resolve the input scientific name through NCBI Taxonomy, cross-check configured or
  auto-selected BUSCO lineages, and preserve a cached taxonomy provenance artifact.
- Preserve UniProt/UniRef subject TaxIDs and organisms, weight description consensus by
  phylogenetic proximity for plants, animals, fungi, and prokaryotes, and generalize
  lineage-specific names from distant low-identity hits.
- Continue UniRef90 fallback after moderate/low-confidence Swiss-Prot assignments and
  choose the strongest combined taxonomic and sequence evidence.
- Add an optional DIAMOND all-vs-all functional-annotation name-consistency audit with
  stable family IDs, conservative safe-equivalent harmonization, review evidence tables,
  threshold/source plots, Sankey integration, and HTML report links.
- Label family thresholds directly, standardize all figure text at 8 pt and widths at
  3.6 or 7.2 inches, and add a gene-level name-consistency pie below the Sankey.
- Place both BUSCO pies and the name-consistency pie in one Sankey summary row, order
  functional-annotation outcomes by database priority, and use higher-contrast
  stage-colored ribbons.
- Remove name consistency from the Sankey flow itself, retain it as a summary pie, connect
  the Input GFF, CDS boundary adjustment, and functional-annotation columns to their boxed
  pies with dashed guides, and label boundary outcomes as Adjusted or No adjustment.
- Rename the adjusted BUSCO panel to Boundary-adjusted CDS, show each BUSCO sample size,
  and label the transcript outcome Already one mRNA per gene.
- Evaluate the gene-level name-consistency pie at the close-family 70/80 threshold, replace
  the misleading No comparable family category with No annotated close-family peer, and
  retain near-identical conflicts as the high-severity subset.
- Separate BUSCO lineage gene-set size from the number of CDS input sequences in Sankey
  panels, and label the comparison tier Close family peer.
- Automatically resolve name conflicts without a manual-review requirement: propagate a
  unique higher-priority product only across direct near-identical pairs and retain other
  independently supported family variation.
- Standardize every functional product against DDBJ/NCBI/EMBL-EBI naming conventions
  before homolog-family consistency analysis, preserve proposed and standardized names in
  the evidence table, generalize common cross-domain descriptions, and report all naming
  actions and residual warnings.
- Add opt-in AHRD-inspired product annotation using DIAMOND against Swiss-Prot or a
  close-reference proteome, with conservative Pfam domain fallback
- Add sequential UniRef90 DIAMOND fallback, including disk-saving taxon-scoped downloads
- Add CDD RPS-BLAST/rpsbproc fallback and a durable Pfam/CDD timing-and-yield comparison
- Cache and checksum official annotation database downloads, preserve existing products,
  and write per-transcript functional evidence and provenance artifacts
- Check annotation runtimes with `msspack doctor` and document offline/local database use
- Add functional-annotation outcomes and their exact gene flows to the pipeline Sankey
- Limit Pfam fallback to similarity-unassigned proteins and parallelize HMMER query shards
- Show Swiss-Prot, UniRef90, Pfam, and CDD outcomes separately in the pipeline Sankey

## 0.5.0 - 2026-07-22

- Add stage-aligned BUSCO composition summaries to pipeline gene-flow Sankey plots
- Improve plot sizing, spacing, label alignment, and omission of zero-count Sankey branches
- Clarify pipeline-stage terminology and optional BUSCO-to-plot workflow documentation

## 0.4.0 - 2026-07-16

- Require Python 3.11+ and remove the Python 3.10 `tomli` compatibility dependency
- Use package-index-safe README image URLs and verify all README assets in source distributions

## 0.3.0 - 2026-07-10

- Include test fixtures, examples, scripts, and documentation assets in source distributions
- Refuse to overwrite existing configs from `msspack init` unless `--force` is supplied
- Require explicit DDBJ tool installation after showing the separate license and platform requirements
- Test declared minimum development dependencies and harden GitHub Actions permissions and action pins
- Modernize Python 3.10 type syntax, cache-directory handling, and command-log quoting

## 0.2.0 - 2026-07-10

- Preserve non-mRNA annotations, comments, shared-parent features, and embedded FASTA sections during GFF processing
- Correct partial-CDS padding coordinates and retain models without explicit exon records
- Resolve products from CDS attributes and prevent ambiguous locus-tag suffix matching
- Replace mtime-only reuse with content-addressed cache state and explicit command-option cache keys
- Add atomic output publication, strict configuration/GFF validation, and safer cleanup/doctor behavior
- Pin reviewed DDBJ tool archive checksums and verify downloads before execution
- Include third-party notices in distributions and add distribution/dependency checks to CI
- Require Python 3.10+ and Biopython 1.87+ to avoid known vulnerable dependency versions

## 0.1.0 - 2026-05-15

- Internalized the MSS converter into `src/msspack/mss_converter/`
- Removed external runtime dependencies on `gff2mss`, `gffread`, `cdskit`, and `gff3sort.pl`
- Added built-in GFF sorting, padding, and annotation-table generation
- Added sequential descriptive stage names and `build-manifest.json`
- Added repo-local integration fixtures, CI, and static analysis hooks
