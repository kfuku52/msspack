from __future__ import annotations

import argparse
import io
import logging
import os
import stat
import sys
import tomllib
from functools import partial
from pathlib import Path
from typing import TypedDict

from . import __version__
from .internal_cli import add_internal_parser, handle_internal
from .utils import (
    MSSPackError,
    atomic_text_writer,
    check_symlink_loop,
    expand_user_path,
    replaceable_file_exists,
    resolve_path,
    resolve_user_path,
)

_OFFLINE_DEMO = """\
Offline demo (run in a fresh directory)
  msspack demo --output msspack-demo &&
  msspack run --config msspack-demo/config.toml \\
    --db-dir msspack_db --no-busco --no-validate

The relative --db-dir path keeps the database beside config.toml even when
MSSPACK_DB_DIR is set.
Open msspack-demo/build/MSSPackDemo/report/index.html for results.
This example skips BUSCO and official DDBJ validation.
Never submit the fictional demo data or results.
"""


def _example_config_text() -> str:
    import importlib.resources

    template = importlib.resources.files("msspack").joinpath("templates/msspack.example.toml")
    return (
        "# Replace the placeholder paths and submission metadata for your project.\n"
        + template.read_text(encoding="utf-8")
    )


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="msspack",
        description="Build DDBJ MSS submission files from genome FASTA and GFF3 annotations.",
        epilog=_OFFLINE_DEMO,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    subparsers = parser.add_subparsers(
        dest="command", required=True, title="commands", metavar="COMMAND",
        help="use 'msspack COMMAND --help' for details",
    )

    init_parser = subparsers.add_parser("init", help="write a starter TOML config")
    init_parser.add_argument("output", help="path to the new TOML config")
    init_parser.add_argument(
        "--force",
        action="store_true",
        help="overwrite an existing config file",
    )

    demo_parser = subparsers.add_parser(
        "demo",
        help="copy the bundled offline demo",
        description=(
            "Copy the bundled inputs and configs without running the workflow.\n"
            "The optional config.functional.toml requires DIAMOND."
        ),
        epilog=_OFFLINE_DEMO,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    demo_parser.add_argument(
        "--output",
        default="msspack-demo",
        help="destination directory (default: msspack-demo)",
    )
    demo_parser.add_argument(
        "--force",
        action="store_true",
        help="overwrite files with the same names as the demo files",
    )

    doctor_parser = subparsers.add_parser("doctor", help="check runtime dependencies")
    doctor_parser.add_argument("--config", help="optional config TOML")

    tools_parser = subparsers.add_parser("tools", help="manage DDBJ tools")
    tools_subparsers = tools_parser.add_subparsers(dest="tools_command", required=True)

    tools_install = tools_subparsers.add_parser("install", help="download DDBJ tools")
    tools_install.add_argument(
        "components",
        nargs="*",
        default=["parser", "transchecker"],
        help="parser, transchecker or ume (case-insensitive, default: parser transchecker)",
    )
    tools_install.add_argument(
        "--reinstall", action="store_true",
        help="download again and replace each installation after verification",
    )
    cache_dir_help = "override the platform cache directory for DDBJ tools (ignores project config)"
    tools_install.add_argument("--cache-dir", help=cache_dir_help)

    tools_list = tools_subparsers.add_parser("list", help="show installed DDBJ tools")
    tools_list.add_argument("--cache-dir", help=cache_dir_help)

    no_validate_help = "skip official DDBJ Parser/transChecker only. Built-in submission review always runs."
    pack_parser = subparsers.add_parser("pack", help="build MSS submission files")
    pack_parser.add_argument("--config", required=True, help="config TOML")
    pack_parser.add_argument(
        "--gzip", action="store_true",
        help="publish .ann.txt.gz and .fasta.gz copies alongside the plain submission files",
    )
    pack_parser.add_argument("--no-validate", action="store_true", help=no_validate_help)

    organelle_parser = subparsers.add_parser(
        "organelles", help="build a separate MISC submission for organelles",
        description="Convert externally annotated GenBank or FASTA/GFF inputs into MSS files "
        "and run configured DDBJ checks. Run and review organelle annotation tools separately. "
        "This command does not predict genes.",
    )
    organelle_parser.add_argument("--config", required=True, help="config TOML with [[organelles]]")
    organelle_parser.add_argument("--no-validate", action="store_true", help=no_validate_help)
    organelle_parser.add_argument(
        "--nuclear-annotation", help="check locus tags and compare metadata with a nuclear ANN",
    )

    run_parser = subparsers.add_parser(
        "run",
        help="build MSS with BUSCO, validation, plots and a report",
    )
    run_parser.add_argument("--config", required=True, help="config TOML")
    run_parser.add_argument(
        "--db-dir",
        default="",
        help="override the configured database root for this run",
    )
    run_parser.add_argument(
        "--force-compute",
        action="store_true",
        help="recompute analysis outputs while retaining downloaded databases",
    )
    run_parser.add_argument("--no-busco", action="store_true", help="skip BUSCO")
    run_parser.add_argument("--no-validate", action="store_true", help=no_validate_help)
    run_parser.add_argument(
        "--no-report",
        action="store_true",
        help="skip the HTML report",
    )

    db_parser = subparsers.add_parser("db", help="inspect msspack databases")
    db_subparsers = db_parser.add_subparsers(dest="db_command", required=True)
    db_status = db_subparsers.add_parser(
        "status",
        help="show resolved database paths and readiness",
    )
    db_status.add_argument("--config", required=True, help="config TOML")
    db_status.add_argument(
        "--db-dir",
        default="",
        help="override the configured database root",
    )

    plot_parser = subparsers.add_parser(
        "plot",
        help="plot pipeline flow and event counts from build logs",
    )
    plot_parser.add_argument("--config", required=True, help="config TOML")
    plot_parser.add_argument("--force", action="store_true", help="rerender plot outputs")

    report_parser = subparsers.add_parser(
        "report",
        help="write an HTML report from an existing build",
    )
    report_parser.add_argument("--config", required=True, help="config TOML")
    report_parser.add_argument("--force", action="store_true", help="rerender plot outputs before writing the report")

    busco_parser = subparsers.add_parser(
        "busco",
        help="compare BUSCO results for genome and CDS inputs/outputs",
    )
    busco_parser.add_argument("--config", required=True, help="config TOML")
    busco_parser.add_argument("--lineage-dataset", help="override BUSCO lineage dataset")
    busco_parser.add_argument("--threads", type=int, help="override BUSCO CPU count")
    busco_parser.add_argument("--force", action="store_true", help="rerun BUSCO even if cached")
    busco_parser.add_argument(
        "--clean-cache",
        action="store_true",
        help="remove temporary BUSCO workspaces for this output directory before running",
    )
    busco_parser.add_argument(
        "--genome",
        dest="run_genome",
        action="store_true",
        default=None,
        help="also run BUSCO on genome FASTA",
    )
    busco_parser.add_argument(
        "--no-genome",
        dest="run_genome",
        action="store_false",
        help="skip BUSCO on genome FASTA even if enabled in the config",
    )
    busco_parser.add_argument(
        "--cds",
        dest="run_cds",
        action="store_true",
        default=None,
        help="run BUSCO on GFF-derived CDS FASTA",
    )
    busco_parser.add_argument(
        "--no-cds",
        dest="run_cds",
        action="store_false",
        help="skip BUSCO on GFF-derived CDS FASTA",
    )
    busco_parser.add_argument(
        "--auto-lineage",
        dest="auto_lineage",
        action="store_true",
        default=None,
        help="override config to auto-select lineage from the input FASTA",
    )
    busco_parser.add_argument(
        "--no-auto-lineage",
        dest="auto_lineage",
        action="store_false",
        help="override config to require an explicit lineage dataset",
    )
    busco_parser.add_argument(
        "--auto-lineage-scope",
        choices=["all", "euk", "prok"],
        help="override BUSCO auto-lineage scope",
    )

    validate_parser = subparsers.add_parser(
        "validate", help="run DDBJ Parser/transChecker on existing MSS files",
        description="Require built-in submission review before running both DDBJ Parser and "
        "transChecker even if disabled in the config.",
    )
    validate_parser.add_argument(
        "--config", help="optional TOML for project approvals, Java, parallelism and tool cache settings"
    )
    ann_help = "existing MSS annotation file (.ann.txt)"
    fasta_help = "matching MSS FASTA file"
    validate_parser.add_argument("--ann", required=True, help=ann_help)
    validate_parser.add_argument("--fasta", required=True, help=fasta_help)
    validate_parser.add_argument(
        "--review-trans-splicing-overlaps", action="store_true",
        help="review Parser JP0082 warnings on declared trans-spliced CDS with disjoint "
        "intervals, retaining the warnings for curator review",
    )

    for command in (pack_parser, run_parser, organelle_parser, validate_parser):
        command.add_argument(
            "--review-exceptions-stdin", action="store_true",
            help="Built-in warnings allow local output and validation. Optionally read a TOML [approvals] table "
            "in place of the entire [project.approvals] table. "
            + ("File redirection is supported." if command is validate_parser
               else "Use a pipe for stdin or put file-based decisions in the config."),
        )

    review_parser = subparsers.add_parser(
        "review-submission", help="write advisory warnings for an existing MSS annotation",
        description="List all findings for correction. Diagnostics never approve a submission.",
    )
    review_parser.add_argument("--ann", required=True, type=Path, help=ann_help)
    review_parser.add_argument(
        "--companion-ann", type=Path, metavar="FILE",
        help="also review a second MSS annotation from the same assembly and compare metadata",
    )
    review_parser.add_argument("--expected-isolate", metavar="VALUE", help="check the verified source isolate")
    review_parser.add_argument("--expected-strain", metavar="VALUE", help="check the verified source strain")
    review_parser.add_argument(
        "--expected-hold-date", metavar="YYYYMMDD", help="check a verified hold date in each annotation",
    )
    review_parser.add_argument(
        "--output", required=True, type=Path, help="write advisory warnings to a separate TSV file"
    )

    prepare_parser = subparsers.add_parser(
        "prepare-submission",
        help="apply selected edits to a new copy of a final MSS annotation",
        description="Select at least one edit for a grouped final ANN. Review the new file "
        "and validate it with the original matching FASTA.",
    )
    prepare_parser.add_argument("--ann", required=True, metavar="FILE", help=ann_help)
    prepare_parser.add_argument(
        "--output", required=True, metavar="NEW_ANN", help="new annotation path (must not exist)",
    )
    prepare_parser.add_argument(
        "--fix-cds-products", action="store_true",
        help="repair recognizable foreign locus identifiers and domain wording in single CDS products",
    )
    introns = prepare_parser.add_mutually_exclusive_group()
    introns.add_argument(
        "--omit-redundant-introns", action="store_true",
        help="omit locus_tag-only introns matching an exact mRNA or CDS junction",
    )
    introns.add_argument(
        "--omit-all-introns", action="store_true",
        help="omit every standalone intron, including all its qualifiers, on curator request",
    )
    prepare_parser.add_argument(
        "--omit-redundant-mrna", action="store_true",
        help="omit unmarked mRNAs fully represented by their CDS, keeping those with "
        "a product qualifier or an explicit partial-end selection",
    )
    prepare_parser.add_argument(
        "--mark-mrna-partial", metavar=("ENTRY", "LOCUS", "END"), nargs=3, action="append",
        default=[], help="confirm evidence for a partial mRNA end shared with the CDS "
        "(5, 3 or both, biological orientation). Repeat for additional selections.",
    )
    prepare_parser.add_argument(
        "--simplify-trna-gene", metavar=("ENTRY", "LOCUS", "ORIGINAL_GENE"), nargs=3,
        action="append", default=[], help="remove the triplet suffix from one curator-confirmed "
        "organelle tRNA gene by exact entry, locus_tag and current gene (e.g. trnH-GUG). "
        "Verify notes separately. They are preserved verbatim. Repeat for additional selections.",
    )

    update_parser = subparsers.add_parser(
        "prepare-update", help="prepare an annotation-only update to existing MSS files",
        description="Rename MSS entries to accessions while preserving sequence bases, CDS "
        "locations and protein IDs. Verify the mapping against public records and run "
        "msspack validate separately.",
    )
    update_parser.add_argument("--ann", required=True, help=ann_help)
    update_parser.add_argument("--fasta", required=True, help=fasta_help)
    update_parser.add_argument(
        "--mapping", required=True,
        help="TSV with one row per entry and the exact header "
        "entry<TAB>accession<TAB>submitter_seqid",
    )
    update_parser.add_argument(
        "--output-dir", required=True,
        help="directory for results (must not already exist)",
    )
    update_parser.add_argument(
        "--retain-utr-features", action="store_true",
        help="keep UTR features even when covered by an mRNA at the same locus on the same strand",
    )

    add_internal_parser(subparsers)

    return parser


def _handle_init(args: argparse.Namespace) -> int:
    output = expand_user_path(args.output)
    output_path = resolve_path(output.parent) / output.name
    if replaceable_file_exists(output_path) and not args.force:
        raise MSSPackError(
            f"Refusing to overwrite existing config: {output_path}. Pass --force to replace it."
        )
    text = _example_config_text()
    with atomic_text_writer(output_path, overwrite="files" if args.force else "never") as handle:
        handle.write(text)
    print(output_path)
    return 0


def _handle_demo(args: argparse.Namespace) -> int:
    from .demo import write_demo_dataset

    output_root = write_demo_dataset(args.output, force=args.force)
    print(output_root)
    print(output_root / "config.toml")
    print(output_root / "config.functional.toml")
    return 0


def _handle_doctor(args: argparse.Namespace) -> int:
    from .config import load_config
    from .doctor import doctor_succeeded, render_doctor_report, run_doctor

    config = load_config(args.config) if args.config else None
    checks = run_doctor(config)
    print(render_doctor_report(config, checks=checks))
    return 0 if doctor_succeeded(checks) else 1


def _handle_tools(args: argparse.Namespace) -> int:
    from .ddbj_tools import DDBJ_LICENSE_URL, install_component, list_installed, normalize_component

    if args.tools_command == "install":
        print(
            "DDBJ validation tools are separately licensed; downloading or using them "
            f"is subject to the DDBJ agreement: {DDBJ_LICENSE_URL}",
            file=sys.stderr,
        )
        components = [normalize_component(name) for name in args.components]
        for component in components:
            item = install_component(
                component,
                cache_dir=args.cache_dir,
                reinstall=args.reinstall,
            )
            print(f"{item.component}\t{item.version}\t{item.root}")
        return 0

    if args.tools_command == "list":
        for item in list_installed(args.cache_dir).values():
            print(f"{item.component}\t{item.version}\t{item.root}")
        return 0

    raise MSSPackError(f"Unsupported tools command: {args.tools_command}")


def _redirected_approval_file() -> os.stat_result | None:
    try:
        info = os.fstat(sys.stdin.fileno())
    except io.UnsupportedOperation:
        return None  # An in-memory stream has no underlying file.
    return info if stat.S_ISREG(info.st_mode) else None


def _read_approvals() -> dict[str, str]:
    try:
        data = tomllib.loads(sys.stdin.read())
    except (OSError, ValueError, OverflowError, RecursionError) as exc:
        raise MSSPackError(f"Cannot read review exceptions from stdin: {exc}") from exc
    if set(data) != {"approvals"} or not isinstance(data["approvals"], dict):
        raise MSSPackError("Expected only an [approvals] table on stdin")
    return data["approvals"]


class _ReviewOptions(TypedDict, total=False):
    review_exceptions: dict[str, str]


class _PackOptions(TypedDict, total=False):
    gzip: bool


def _review_options(args: argparse.Namespace) -> _ReviewOptions:
    if not args.review_exceptions_stdin:
        return {}
    if _redirected_approval_file() is not None:
        raise MSSPackError(
            "Cannot protect a redirected approval file from build outputs. "
            "Put the reviewed IDs and reasons in [project.approvals] or supply a pipe."
        )
    return {"review_exceptions": _read_approvals()}


def _handle_pack(args: argparse.Namespace) -> int:
    from .pipeline import run_pipeline

    options: _PackOptions = {"gzip": True} if args.gzip else {}
    outputs = run_pipeline(args.config, validate=not args.no_validate, **options, **_review_options(args))
    print(outputs.ann_path)
    print(outputs.fasta_path)
    if args.gzip:
        for path in outputs.gzip_paths:
            print(path)
    return 0


def _handle_organelles(args: argparse.Namespace) -> int:
    from .organelles import prepare_organelles

    outputs = prepare_organelles(args.config, validate=not args.no_validate,
                                nuclear_annotation=args.nuclear_annotation, **_review_options(args))
    print(outputs.ann_path)
    print(outputs.fasta_path)
    print(outputs.summary_path)
    print(outputs.report_path)
    return 0


def _handle_run(args: argparse.Namespace) -> int:
    from .databases import render_database_status
    from .workflow import run_all

    artifacts = run_all(
        args.config,
        database_dir=args.db_dir,
        force_compute=args.force_compute,
        run_busco=not args.no_busco,
        validate=not args.no_validate,
        write_report=not args.no_report,
        **_review_options(args),
    )
    print(render_database_status(artifacts.database_status))
    print(artifacts.pipeline.ann_path)
    print(artifacts.pipeline.fasta_path)
    print(artifacts.plots.gene_flow_svg)
    if artifacts.report is not None:
        print(artifacts.report.index_html)
    print(f"duration_seconds\t{artifacts.duration_seconds:.3f}")
    return 0


def _handle_db(args: argparse.Namespace) -> int:
    from .config import load_config
    from .config_models import database_directory_override
    from .databases import collect_database_status, render_database_status

    if args.db_command == "status":
        with database_directory_override(args.db_dir):
            status = collect_database_status(load_config(args.config))
        print(render_database_status(status))
        return 0
    raise MSSPackError(f"Unsupported db command: {args.db_command}")


def _handle_plot(args: argparse.Namespace) -> int:
    from .pipeline_plots import run_pipeline_plots, summarize_pipeline_plots

    artifacts = run_pipeline_plots(args.config, force=args.force)
    print(artifacts.root)
    print(artifacts.summary_tsv)
    print(artifacts.gene_flow_svg)
    print(artifacts.gene_flow_pdf)
    print(artifacts.event_counts_svg)
    print(artifacts.event_counts_pdf)
    print(artifacts.coordinate_duplicates_svg)
    print(artifacts.coordinate_duplicates_pdf)
    if artifacts.name_consistency_svg.exists():
        print(artifacts.name_consistency_svg)
        print(artifacts.name_consistency_pdf)
        print(artifacts.source_consistency_svg)
        print(artifacts.source_consistency_pdf)
    for line in summarize_pipeline_plots(artifacts):
        print(line)
    return 0


def _handle_report(args: argparse.Namespace) -> int:
    from .report import run_html_report

    artifacts = run_html_report(args.config, force=args.force)
    print(artifacts.root)
    print(artifacts.index_html)
    return 0


def _handle_busco(args: argparse.Namespace) -> int:
    from .busco import run_busco_comparison, summarize_busco_artifacts

    outputs = run_busco_comparison(
        args.config,
        lineage_dataset=args.lineage_dataset or "",
        threads=args.threads,
        force=args.force,
        clean_cache=args.clean_cache,
        prepare_only=True,
        auto_lineage=args.auto_lineage,
        auto_lineage_scope=args.auto_lineage_scope or "",
        run_genome=args.run_genome,
        run_cds=args.run_cds,
    )
    print(outputs.root)
    if outputs.cds is not None:
        print(outputs.cds.comparison_tsv)
        print(outputs.cds.comparison_svg)
        print(outputs.cds.comparison_pdf)
    if outputs.genome is not None:
        print(outputs.genome.comparison_tsv)
        print(outputs.genome.comparison_svg)
        print(outputs.genome.comparison_pdf)
    for line in summarize_busco_artifacts(outputs):
        print(line)
    return 0


def _handle_validate(args: argparse.Namespace) -> int:
    from .validation import ValidationArtifacts, check_validation_outputs, validate_existing

    validate = partial(validate_existing, config_file=args.config, ann_path=args.ann, fasta_path=args.fasta)
    if args.review_trans_splicing_overlaps:
        validate = partial(validate, review_trans_splicing_overlaps=True)
    if args.review_exceptions_stdin:
        info = _redirected_approval_file()
        if info is not None:
            artifacts = ValidationArtifacts.for_existing_submission(
                ann_path=resolve_user_path(args.ann), fasta_path=resolve_user_path(args.fasta),
            )
            check_validation_outputs(artifacts, redirected_input=info)
        outputs = validate(review_exceptions=_read_approvals(), redirected_input=info)
    else:
        outputs = validate()
    for path in outputs.values():
        print(path)
    return 0


def _handle_prepare_update(args: argparse.Namespace) -> int:
    from .submission_update import prepare_update

    output = prepare_update(
        ann_path=expand_user_path(args.ann),
        fasta_path=expand_user_path(args.fasta),
        mapping_path=expand_user_path(args.mapping),
        output_dir=expand_user_path(args.output_dir),
        retain_utr_features=args.retain_utr_features,
    )
    print(output)
    print("Prepared locally; verify the accession mapping and run msspack validate before submission.")
    return 0


def _handle_review_submission(args: argparse.Namespace) -> int:
    from .submission_review import write_submission_review

    output = expand_user_path(args.output)
    annotation = expand_user_path(args.ann)
    companion = expand_user_path(args.companion_ann) if args.companion_ann is not None else None
    check_symlink_loop(annotation)
    if companion is not None:
        check_symlink_loop(companion)
    check_symlink_loop(output)
    count = write_submission_review(
        annotation, output, companion_ann=companion, require_source=True, expected_isolate=args.expected_isolate,
        expected_strain=args.expected_strain, expected_hold_date=args.expected_hold_date,
    )
    print(f"{output}\t{count} warnings")
    return 0


def _handle_prepare_submission(args: argparse.Namespace) -> int:
    from .submission_prepare import prepare_submission

    output = expand_user_path(args.output)
    counts = prepare_submission(
        expand_user_path(args.ann), output,
        omit_redundant_introns=args.omit_redundant_introns,
        omit_all_introns=args.omit_all_introns,
        omit_redundant_mrna=args.omit_redundant_mrna,
        mark_mrna_partial=args.mark_mrna_partial,
        simplify_trna_gene=args.simplify_trna_gene,
        fix_cds_products=args.fix_cds_products,
    )
    summary = (
        f"{output}\tomitted_introns={counts.omitted_introns}\tretained_introns={counts.retained_introns}"
        f"\tomitted_mrnas={counts.omitted_mrnas}\tmarked_mrna_ends={counts.marked_mrna_ends}"
    )
    if args.simplify_trna_gene:
        summary += f"\tsimplified_trna_genes={counts.simplified_trna_genes}"
    if args.fix_cds_products:
        summary += f"\tfixed_cds_products={counts.fixed_cds_products}"
    print(summary)
    return 0


def _dispatch(args: argparse.Namespace) -> int:
    handlers = {
        "init": _handle_init,
        "demo": _handle_demo,
        "doctor": _handle_doctor,
        "tools": _handle_tools,
        "pack": _handle_pack,
        "organelles": _handle_organelles,
        "run": _handle_run,
        "db": _handle_db,
        "plot": _handle_plot,
        "report": _handle_report,
        "busco": _handle_busco,
        "validate": _handle_validate,
        "review-submission": _handle_review_submission,
        "prepare-submission": _handle_prepare_submission,
        "prepare-update": _handle_prepare_update,
        "internal": handle_internal,
    }
    handler = handlers.get(args.command)
    if handler is None:
        raise MSSPackError(f"Unsupported command: {args.command}")
    return handler(args)


def main(argv: list[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)
    # The console shows informational edit summaries. Callers embedding the CLI
    # with an argument list retain their own logging configuration.
    console = argv is None and args.command in {"prepare-submission", "prepare-update"}
    if console:
        logger = logging.getLogger("msspack.submission_checks")
        previous_level = logger.level
        handler = logging.StreamHandler()
        logger.setLevel(logging.INFO)
        logger.addHandler(handler)
    try:
        return _dispatch(args)
    except MSSPackError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    except (KeyError, OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    finally:
        if console:
            logger.removeHandler(handler)
            logger.setLevel(previous_level)


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
