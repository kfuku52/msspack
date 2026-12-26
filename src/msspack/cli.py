from __future__ import annotations

import argparse
import sys
from pathlib import Path

from . import __version__
from .internal_cli import add_internal_parser, handle_internal
from .utils import MSSPackError, atomic_text_writer, replaceable_file_exists


def _example_config_text() -> str:
    import importlib.resources

    template = importlib.resources.files("msspack").joinpath("templates/msspack.example.toml")
    return (
        "# Replace the placeholder paths and submission metadata for your project.\n"
        + template.read_text(encoding="utf-8")
    )


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="msspack")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    subparsers = parser.add_subparsers(dest="command", required=True)

    init_parser = subparsers.add_parser("init", help="write a starter config")
    init_parser.add_argument("output", help="path to the new TOML config")
    init_parser.add_argument(
        "--force",
        action="store_true",
        help="overwrite an existing config file",
    )

    demo_parser = subparsers.add_parser(
        "demo",
        help="write the bundled not-for-submission demonstration dataset",
    )
    demo_parser.add_argument(
        "--output",
        default="msspack-demo",
        help="destination directory (default: msspack-demo)",
    )
    demo_parser.add_argument(
        "--force",
        action="store_true",
        help="overwrite bundled demo files already present in the destination",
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
    tools_install.add_argument("--cache-dir")

    tools_list = tools_subparsers.add_parser("list", help="show installed DDBJ tools")
    tools_list.add_argument("--cache-dir")

    pack_parser = subparsers.add_parser("pack", help="build MSS submission files")
    pack_parser.add_argument("--config", required=True, help="config TOML")
    pack_parser.add_argument("--no-validate", action="store_true")

    organelle_parser = subparsers.add_parser(
        "organelles", help="convert external organelle annotations into a separate MISC submission",
        description="Convert externally annotated GenBank or FASTA/GFF inputs into MSS files and validate them. "
        "Run and review organelle annotation tools separately; this command does not predict genes.",
    )
    organelle_parser.add_argument("--config", required=True, help="config TOML with [[organelles]]")
    organelle_parser.add_argument("--no-validate", action="store_true")
    organelle_parser.add_argument("--nuclear-annotation", help="check locus tags against an existing nuclear MSS file")

    run_parser = subparsers.add_parser(
        "run",
        help="run BUSCO, MSS generation, validation, plots, and report",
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
    run_parser.add_argument(
        "--no-validate",
        action="store_true",
        help="skip DDBJ Parser/transChecker",
    )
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
        help="render stage-wise pipeline Sankey and event-count plots from existing build logs",
    )
    plot_parser.add_argument("--config", required=True, help="config TOML")
    plot_parser.add_argument("--force", action="store_true", help="rerender plot outputs")

    report_parser = subparsers.add_parser(
        "report",
        help="render an HTML summary report from an existing build, plots, validation, and BUSCO outputs",
    )
    report_parser.add_argument("--config", required=True, help="config TOML")
    report_parser.add_argument("--force", action="store_true", help="rerender plot outputs before writing the report")

    busco_parser = subparsers.add_parser(
        "busco",
        help="run BUSCO on genome FASTA and GFF-derived CDS inputs/outputs and compare them",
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
        "validate", help="run Parser/transChecker on existing files"
    )
    validate_parser.add_argument("--config", help="optional config TOML")
    validate_parser.add_argument("--ann", required=True, help="annotation file")
    validate_parser.add_argument("--fasta", required=True, help="sequence file")

    review_parser = subparsers.add_parser(
        "review-submission", help="write advisory warnings for an existing MSS annotation",
    )
    review_parser.add_argument("--ann", required=True, type=Path)
    review_parser.add_argument("--output", required=True, type=Path, help="warning TSV")

    update_parser = subparsers.add_parser(
        "prepare-update", help="prepare existing MSS files for an annotation-only update"
    )
    update_parser.add_argument("--ann", required=True)
    update_parser.add_argument("--fasta", required=True)
    update_parser.add_argument("--mapping", required=True)
    update_parser.add_argument("--output-dir", required=True)
    update_parser.add_argument("--retain-utr-features", action="store_true")

    add_internal_parser(subparsers)

    return parser


def _handle_init(args: argparse.Namespace) -> int:
    output = Path(args.output).expanduser()
    output_path = output.parent.resolve() / output.name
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


def _handle_pack(args: argparse.Namespace) -> int:
    from .pipeline import run_pipeline

    outputs = run_pipeline(args.config, validate=not args.no_validate)
    print(outputs.ann_path)
    print(outputs.fasta_path)
    return 0


def _handle_organelles(args: argparse.Namespace) -> int:
    from .organelles import prepare_organelles

    outputs = prepare_organelles(args.config, validate=not args.no_validate,
                                nuclear_annotation=args.nuclear_annotation)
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
    from .validation import validate_existing

    outputs = validate_existing(
        config_file=args.config,
        ann_path=args.ann,
        fasta_path=args.fasta,
    )
    for path in outputs.values():
        print(path)
    return 0


def _handle_prepare_update(args: argparse.Namespace) -> int:
    from .submission_update import prepare_update

    output = prepare_update(
        ann_path=Path(args.ann), fasta_path=Path(args.fasta),
        mapping_path=Path(args.mapping), output_dir=Path(args.output_dir),
        retain_utr_features=args.retain_utr_features,
    )
    print(output)
    print("Prepared locally; verify the accession mapping and run msspack validate before submission.")
    return 0


def _handle_review_submission(args: argparse.Namespace) -> int:
    from .submission_review import write_submission_review

    output = args.output.expanduser()
    count = write_submission_review(args.ann.expanduser(), output)
    print(f"{output}\t{count} warnings")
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
    try:
        return _dispatch(args)
    except MSSPackError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    except (KeyError, OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
