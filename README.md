![msspack — Genome FASTA and GFF3 to validated DDBJ MSS submissions](https://raw.githubusercontent.com/kfuku52/msspack/main/docs/assets/msspack-header.png)

# msspack

![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-blue)
![License MIT](https://img.shields.io/badge/license-MIT-green)
![CI](https://github.com/kfuku52/msspack/actions/workflows/ci.yml/badge.svg)
![Linted with Ruff](https://img.shields.io/badge/lint-ruff-46a2f1)
![Type checked with mypy](https://img.shields.io/badge/type%20check-mypy-2a6db2)

`msspack` converts a genome FASTA and GFF3 annotation into DDBJ MSS `.ann.txt` and
`.fasta` files and can validate them with the official DDBJ tools. A single TOML
config controls gene-model cleanup, submission metadata, optional functional
annotation, BUSCO comparisons, plots, and an HTML run report.

For submission requirements, see the DDBJ
[MSS - Mass Submission System](https://www.ddbj.nig.ac.jp/ddbj/mss-e.html)
documentation.

## Features

- Clean gene models and render MSS annotation and FASTA files with `COMMON` records
- Preserve mixed GFF3 annotations, including coding transcripts, non-coding RNAs,
  pseudogenes, repeats, regulatory regions, and other INSDC feature types
- Run the official DDBJ `Parser` and `transChecker`
- Reuse unchanged intermediates while recording logs, metrics, and a build manifest
- Optionally assign conservative protein products from Swiss-Prot, UniRef90, Pfam,
  and CDD
- Compare BUSCO results before and after CDS-boundary adjustment
- Generate a stage-wise pipeline Sankey, supporting figures, and a linked HTML report
- Ship a compact, deliberately non-submittable demonstration dataset

## Installation

Install `msspack` directly from GitHub:

```bash
python -m pip install git+https://github.com/kfuku52/msspack.git
```

Python 3.11 or newer is required; an isolated environment is recommended. CI tests
Python 3.11 through 3.14. The Git URL requires Git on PATH; pip installs the
Python dependencies (Biopython and ReportLab), but not external runtime tools.

With conda or mamba, install the external runtime tools in the same environment:

```bash
conda create -n msspack -c conda-forge -c bioconda "python>=3.11" pip openjdk busco diamond hmmer
conda activate msspack
python -m pip install git+https://github.com/kfuku52/msspack.git
```

`openjdk` provides the `java` command used by the DDBJ validation tools. BUSCO,
DIAMOND, and HMMER are optional. CDD annotation additionally requires `rpsblast` and
`rpsbproc`; `msspack doctor` reports which tools are needed for the enabled features.

CI exercises the core pipeline on Linux and macOS. Automated installation and
execution of the DDBJ `Parser` and `transChecker` support those platforms. Native
Windows is not currently tested; use WSL or run the DDBJ Windows tools separately.

## Quick Start

Create and edit a starter config:

```bash
msspack init my_submission.toml
```

Both `init` and `demo` refuse to overwrite existing files, including dangling
symlinks. With `--force`, they can replace a regular file or a symlink at an
output filename without following the link. Parent directories may be symlinks.
Neither command replaces directories or special files such as FIFOs.

Without `--force`, both commands stop if another process creates a destination
file after the initial check. On filesystems without hard links, they still
create files exclusively, but readers may see a partial file during the copy.

To try the complete core workflow without preparing input data:

```bash
msspack demo --output msspack-demo
(
  cd msspack-demo &&
  msspack run --config config.toml --no-busco --no-validate
)
```

The subshell keeps subsequent commands in your original directory. Outputs are
under `msspack-demo/build/MSSPackDemo/`; see the [output guide](docs/usage.md#outputs-and-interpretation).

`demo` checks all destination filenames and reads the entire bundle before
writing. It replaces only the bundled filenames, one file at a time.

The bundled demo uses a fictional organism, fictional sequence and locus IDs, and
deliberately invalid BioProject, BioSample, and SRA accessions. It is suitable for
testing, but its MSS output must not be submitted. The optional
`config.functional.toml` uses the included local protein reference and DIAMOND
without downloading external annotation databases.

Install the DDBJ validation-tool versions reviewed for this `msspack` release:

```bash
msspack tools install
```

The DDBJ tools are downloaded from DDBJ and are not distributed under the `msspack`
MIT license. Review the
[DDBJ validation-tool agreement](https://www.ddbj.nig.ac.jp/ddbj/mss-tool-e.html)
before installing or using them. `msspack pack` does not download these tools
implicitly; when validation is enabled, install them explicitly first.

Check the completed config and runtime environment, then run the complete workflow:

```bash
msspack doctor --config my_submission.toml
msspack run --config my_submission.toml
```

`run` prepares the input models, runs the configured BUSCO comparisons and functional
annotation, builds the MSS files, runs enabled validation, renders the Sankey and
supporting figures, and writes the HTML report. Individual stages can still be run
separately.

For a lighter run:

```bash
msspack run --config my_submission.toml --no-busco --no-validate --no-report
```

`--force-compute` rebuilds analysis outputs but retains downloaded databases.
Submission files are published together after successful generation and enabled
validation. See [input, publication, and cache integrity](docs/execution-integrity.md)
for failed-run recovery, concurrent jobs, and retained submission generations.
`report` creates or reuses the pipeline plots. Run
`msspack plot --config my_submission.toml` only when the standalone Sankey and
supporting figures are needed without an HTML report.

Coordinate duplicate removal also produces a genome-browser-style comparison of
kept and removed gene models. By default the figure shows the first 50 removed
genes, while its TSV retains all rows. Set `plots.coordinate_duplicate_limit` in
the config to change the figure limit.

Exact-coordinate gene collisions use `pipeline.coordinate_duplicate_policy =
"longest_valid_cds"` by default. Candidates are ranked by valid translated CDS,
fewer internal stops, start/stop completeness, fewer ambiguous amino acids,
longer total CDS, and finally fewer introns. This uses only the input GFF3,
reference FASTA, and configured genetic code. Set the policy to `"first"` for the
legacy input-order behavior or `"keep_all"` to disable automatic removal.

The species-specific configs in [`examples/`](examples/) are sanitized schema
examples. Replace every placeholder path and submitter field before use.

### Annotation-only updates of existing entries

Use `msspack prepare-update` to rename existing MSS entries to verified accessions
while preserving bases, CDS locations and protein IDs. It also omits exon/UTR
features represented by mRNA locations. See the [update guide](docs/annotation-updates.md)
for the mapping format, commands and validation requirements.

### GFF3 feature handling

`pack` and `run` select one mRNA/transcript per parent gene before conversion,
ranked by total CDS length, then total UTR length, then transcript start, end,
and ID. The converter can represent alternative isoforms when called directly;
the main pipeline does not preserve all isoforms. See the [input guide](docs/usage.md#inputs).

CDS boundary adjustment is restricted to the targeted coding transcript. Its exon,
start/stop codon, UTR, and intron rows are synchronized afterward; other transcripts
and non-coding genes are not adjusted. Every adjusted model is checked for parent-child
containment, three-base terminal codons, and UTR/CDS overlap before the next stage.

The MSS converter emits mRNA for coding transcripts by default, including models
whose exon coverage is identical to their CDS. It uses exon locations, or joined
CDS/UTR segments when exons are absent, to describe the mature transcript without
including introns. CDS features and transcripts without a CDS are retained.
Exons represented by mRNA locations are not emitted as
independent features. UTR sequence remains in the mRNA location; independent UTR
features are omitted by default. Set `pipeline.retain_utr_features = true` (or
`--retain-utr-features` in the internal converter) to retain them. Standalone
annotations without a representing mRNA are retained. Conversion metrics count
emitted mRNAs and redundant exon/UTR omissions.

For submissions where the curator requests CDS-only representation, set
`pipeline.omit_redundant_mrna = true`. This omits mRNAs represented in full
by a single surviving CDS. See [submission review options](docs/usage.md#submission-review).

rRNA, tRNA, tmRNA, ncRNA, repeat, regulatory, mobile-element, peptide, and other
recognized GFF3 annotations are retained and mapped to DDBJ-supported INSDC feature
keys. Pseudogenes are encoded as DDBJ-compatible `misc_feature` records with
`locus_tag`, `gene`, and controlled `pseudogene` qualifiers because the current DDBJ
MSS Parser forbids the INSDC `gene` key for new submissions. Common Sequence Ontology
aliases such as `miRNA`, `promoter`, `tandem_repeat`, and `transposable_element` are
mapped to their corresponding INSDC feature and controlled qualifier. A non-structural
GFF3 type without a direct INSDC mapping is retained as `misc_feature` with its
original type in `note`; it is never silently discarded. GFF3 `start_codon` and
`stop_codon` rows remain synchronized structural metadata because they are represented
by the CDS location rather than independent MSS feature keys. See the official
[DDBJ feature-key definitions](https://www.ddbj.nig.ac.jp/ddbj/features-e.html).

CDS fragments explicitly labelled in `Note` as `coding region represented as
misc_feature because of ...` are joined into one `misc_feature` per transcript.
Their coding locations, strand, locus tag, replacement reason, partial status,
and transcript ID are retained; the annotated product name is recorded in `note`.
Other `misc_feature` records remain independent.

## Command Workflow

```mermaid
flowchart LR
  Inputs["Genome FASTA + GFF3"]
  Config["TOML config"]
  DB["Project or shared DB root"]

  subgraph Run["msspack run — complete workflow"]
    direction LR
    Preflight["msspack doctor checks<br/>Automatic preflight"]
    Busco["msspack busco<br/>Prepare models + compare BUSCO"]
    Pack["msspack pack<br/>Prepare models + build MSS<br/>Configured annotation/validation"]
    Plot["msspack plot<br/>Sankey + supporting plots"]
    Report["msspack report<br/>HTML report"]
    Preflight --> Busco --> Pack --> Plot --> Report
  end

  Inputs --> Preflight
  Config --> Preflight
  DB --> Preflight

  style Run fill:#dbeafe,stroke:#1d4ed8,stroke-width:2px,color:#111827
```

`msspack run` is the enclosing orchestrator. The commands shown inside the box are
the standalone entry points corresponding to its stages; `run` invokes their
underlying library operations rather than launching nested CLI processes. Config
settings and `--no-*` options determine which optional work is performed. The BUSCO
stage and `pack` reuse the same normalized, boundary-adjusted intermediates, and
`doctor`, `busco`, `pack`, `plot`, and `report` remain available for targeted runs.

| Command | Purpose |
| --- | --- |
| `msspack init my_submission.toml` | Write a starter TOML config |
| `msspack demo --output msspack-demo` | Write the bundled not-for-submission test dataset |
| `msspack doctor --config my_submission.toml` | Check the config, inputs, and required tools |
| `msspack tools install` | Download the reviewed DDBJ validation tools |
| `msspack tools list` | Show installed DDBJ validation tools |
| `msspack db status --config my_submission.toml` | Show the resolved database root and resource readiness |
| `msspack run --config my_submission.toml` | Orchestrate configured BUSCO, MSS generation, validation, plots, and report |
| `msspack busco --config my_submission.toml` | Compare BUSCO results for input and processed sequences |
| `msspack pack --config my_submission.toml` | Clean models, run configured annotation, then build and validate the MSS files |
| `msspack organelles --config my_submission.toml` | Build the separate MISC submission from supplied organelle annotations ([organelle guide](docs/organelles.md)) |
| `msspack review-submission --ann FILE --output TSV` | Write advisory warnings for an existing MSS annotation |
| `msspack prepare-update --ann FILE --fasta FILE --mapping TSV --output-dir DIR` | Prepare existing files for an annotation-only update |
| `msspack validate --ann FILE --fasta FILE` | Validate existing MSS files |
| `msspack plot --config my_submission.toml` | Render the pipeline Sankey and supporting figures |
| `msspack report --config my_submission.toml` | Render/reuse plots and write the HTML report |

## Example Outputs

The main output of `msspack plot` is a stage-wise Sankey diagram that follows gene
models from the input GFF through filtering, boundary adjustment, functional
annotation, and final MSS output. A horizontal event-count chart provides the
supporting counts and distinguishes genes from transcripts. When annotation
consistency is enabled, additional figures summarize threshold sensitivity and
evidence-source agreement.

If CDS BUSCO results are available, the Sankey adds pies for the input and
boundary-adjusted CDS sets. A name-consistency pie appears in the same summary row when
that audit is enabled. Zero-count branches are omitted from the Sankey but remain
available in the event-count plot and TSV files.

When either official DDBJ validation tool is enabled, the Sankey adds a final-MSS
validation band with the Parser and transChecker versions and PASS/FAIL status. Parser
diagnostic counts and transChecker translated-CDS counts are also retained in a
structured JSON summary and shown in the HTML report with links to the full logs.
transChecker passes only when both output record counts match the final annotation's
CDS count; a tool skipped after an earlier failure is reported as NOT RUN.

Functional annotation adds a stage ordered by assignment priority: Swiss-Prot, an
optional close-reference database, UniRef90, Pfam, CDD, preserved products, and
unannotated rows.

The figure below is from the complete Pluau run with Swiss-Prot, taxon-scoped
UniRef90, Pfam, CDD, BUSCO, the close-family name-consistency audit, and official
DDBJ Parser/transChecker validation enabled.

![Pluau msspack pipeline gene-flow Sankey diagram with BUSCO, name-consistency, and DDBJ validation summaries](docs/assets/sample-pipeline-gene-flow.sankey.svg)

[Download the PDF version](docs/assets/sample-pipeline-gene-flow.sankey.pdf).

### Product-name examples

These representative products are taken from the same example run. The table shows
the standardized names written to `ann.txt` and their supporting database records.

| Source | Final product name | Evidence |
| --- | --- | --- |
| Swiss-Prot | `glyceraldehyde-3-phosphate dehydrogenase B` | `P12860` |
| Swiss-Prot | `DNA-directed RNA polymerase V subunit 7` | `A6QRA1` |
| Swiss-Prot | `mechanosensitive ion channel protein 6` | `Q9SYM1` |
| UniRef90 | `DNA 5'-3' helicase FANCJ` | `UniRef90_A0A9R0IUZ0` |
| UniRef90 | `signal peptidase complex catalytic subunit SEC11` | `UniRef90_A0AAD3S319` |
| UniRef90 | `tRNA (adenine(58)-N(1))-methyltransferase non-catalytic subunit TRM6` | `UniRef90_A0AAD3SMY0` |
| Pfam | `HMG (high mobility group) box domain-containing protein` | `PF00505` |
| Pfam | `bZIP transcription factor domain-containing protein` | `PF00170` |
| Pfam | `casparian strip membrane protein domain-containing protein` | `PF04535` |
| CDD | `UDP-glycosyltransferase family protein` | `cd03784` |
| CDD | `plant-specific B3-DNA binding domain-containing protein` | `cd10017` |
| CDD | `cytochrome P450 (CYP) superfamily protein` | `cl41757` |

## Configuration

Run `msspack init my_submission.toml`, then edit the generated file. It contains the
required project, input, sample, submission, submitter, reference, and assembly metadata;
the [starter example](examples/msspack.example.toml) shows common settings, not
every accepted key or omission default. For path resolution, overrides, omitted
settings, and output formats, see the [usage guide](docs/usage.md).

Common optional settings are:

```toml
[databases]
root = "msspack_db"

[functional_annotation]
enabled = true
pfam_enabled = true
cdd_enabled = true

[functional_annotation.consistency]
enabled = true

[busco]
run_cds = true
run_genome = false
auto_lineage = true
threads = 8
```

In `[submission]`, omit `hold_date` when the records should be released immediately.
Set it to a `YYYYMMDD` date only when requesting Hold-Until-Published; the generated
annotation then includes the DDBJ `DATE/hold_date` row.

In `[sample]`, set the optional `tissue_type` and `isolation_source` values when they
apply, using values consistent with the linked BioSample. They are emitted as source
feature qualifiers on every submitted sequence. In `[st_comment]`, specify
`genome_coverage` as a positive number followed by `x`, such as `297x`, or
`"Unknown"` when depth is unavailable. A legacy uppercase suffix such as `297X`
is rendered as the DDBJ-preferred `297x`.

- Functional annotation can combine Swiss-Prot, an optional close-reference proteome,
  UniRef90, Pfam, and CDD. Similarity searches precede the domain fallbacks. Set
  `uniref90_enabled = true` with an appropriate `uniref90_taxon_id`; downloading full
  UniRef90 is usually unnecessary.
- Relative `databases.root` paths are resolved from the TOML file, so downloads go to
  `msspack_db/` beside the config by default. To reuse databases across projects, set
  an absolute path such as `root = "/data/shared/msspack_db"` or pass
  `msspack run --config my_submission.toml --db-dir /data/shared/msspack_db`.
- Concurrent jobs coordinate each database download and index build with shared
  heartbeat locks. A waiting job rechecks the completed resource instead of
  downloading it again; abandoned locks are recovered automatically. CDD data and
  extracted RPS-BLAST databases are stored as immutable content-addressed versions,
  so jobs using different sources cannot replace one another's active files. Leave
  `busco.download_path` empty to place BUSCO data under the same database root.
- `msspack db status --config my_submission.toml` reports the active project/shared
  root and each resource. `--force-compute` removes only analysis caches, not database
  files, and refuses unsafe broad output roots that contain configured data or cache
  directories. Local database paths can still be supplied for offline runs.
- For functional annotation, taxonomy is inferred from `sample.scientific_name` and
  cross-checked against BUSCO without assuming that the input is a plant.
- Product names are standardized to DDBJ/NCBI/EMBL-EBI conventions before the family
  audit. Uninformative evidence remains `hypothetical protein`. Default
  identity/mutual-coverage thresholds are 90/90%, 70/80%, and 40/60% for
  near-identical, close-family, and broad homologs.
- BUSCO compares CDS derived from the input and boundary-adjusted GFF by default.
  Enable `run_genome` only when a genome-level comparison is also needed.
- Successful BUSCO runs discard their raw working directories after caching the
  structured summaries. Failed runs retain raw output for diagnostics.

Run `msspack doctor --config my_submission.toml` after enabling optional databases or
BUSCO. Detailed evidence, naming decisions, consistency tables, timings, plots, and
the HTML report are written under `final/`, `logs/`, `busco/`, `plots/`, and `report/`
in the configured output directory.

## Development

See [`CONTRIBUTING.md`](CONTRIBUTING.md) for the contributor workflow and
[`RELEASE.md`](RELEASE.md) for release steps.

The contributor guide is the command reference for environment setup, offline
smoke tests, checks by change, and optional external-tool regressions. Start there
before using real datasets or clearing build/database caches.

## Attribution

The MSS conversion layer builds on ideas and code paths adapted from Taro Maeda's
MIT-licensed [`GFF2MSS`](https://github.com/maedat/GFF2MSS) project. The current
converter is implemented in `src/msspack/mss_converter/`.

See [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md) for license and attribution
details.

### Organelle genomes

Prepare and review organelle annotations with external tools such as Chloe or
PMGA, then supply their annotated GenBank or FASTA/GFF output through optional
`[[organelles]]` inputs. msspack converts those annotations into a separate MISC
submission alongside the nuclear files and validates the submission format.
`msspack organelles --config config.toml` prepares only the organelle submission,
preserving completed nuclear analysis. Annotation tools and their databases are
managed separately. The report stacks organelle CDS/RNA feature flows below the
nuclear **Pipeline gene flow** chart, with one panel per organelle input.
Optional `assessment_json` inputs add externally calculated functional classes
and reference-gene recovery panels; missing assessments remain explicitly unavailable.
External per-CDS Swiss-Prot evidence adds hit/no-hit counts to the Sankey;
unsearched CDS are **not assessed**, and RNA is **not applicable**.
See the [organelle input and submission guide](docs/organelles.md).

## License

`msspack` is distributed under the MIT License. See [`LICENSE`](LICENSE).
