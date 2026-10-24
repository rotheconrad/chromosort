"""Top-level ChromoSort command dispatcher."""

import argparse
import sys
from . import __version__

from . import (
    clean,
    cut,
    evaluate,
    fix_contigs,
    gafprep,
    gapfill,
    graph_map,
    manual,
    plot,
    reference_order,
    scaffold,
    readplot,
    workflow,
)


def main(argv=None):
    if argv is None:
        argv = sys.argv[1:]

    parser = argparse.ArgumentParser(
        prog="chromo",
        description=(
            "Reference-order, clean, fix, cut, manually edit, scaffold, gapfill, "
            "plot, map graph coordinates, write AGP provenance sidecars, prepare "
            "targeted GAF inputs, and review genome assembly contigs."
        ),
    )
    parser.add_argument(
        "command",
        nargs="?",
        choices=[
            "sort",
            "clean",
            "eval",
            "fix",
            "cut",
            "manual",
            "gafprep",
            "scaffold",
            "gapfill",
            "plot",
            "graph-map",
            "reads",
            "workflow",
            "investigate",
            "serve",
        ],
        help="Subcommand to run.",
    )
    parser.add_argument("--version", action="version", version=f"ChromoSort {__version__}")
    if argv and argv[0] == "--version":
        parser.parse_args(argv)
        return

    if not argv or argv[0] in {"-h", "--help"}:
        parser.print_help()
        return

    command = argv[0]
    remaining = argv[1:]
    if command == "sort":
        reference_order.main(remaining, prog="chromo sort")
    elif command == "clean":
        clean.main(remaining, prog="chromo clean")
    elif command == "eval":
        evaluate.main(remaining, prog="chromo eval")
    elif command == "fix":
        fix_contigs.main(remaining, prog="chromo fix")
    elif command == "cut":
        cut.main(remaining, prog="chromo cut")
    elif command == "manual":
        manual.main(remaining, prog="chromo manual")
    elif command == "gafprep":
        gafprep.main(remaining, prog="chromo gafprep")
    elif command == "scaffold":
        scaffold.main(remaining, prog="chromo scaffold")
    elif command == "gapfill":
        gapfill.main(remaining, prog="chromo gapfill")
    elif command == "plot":
        plot.main(remaining, prog="chromo plot")
    elif command == "graph-map":
        graph_map.main(remaining, prog="chromo graph-map")
    elif command == "reads":
        readplot.main(remaining, prog="chromo reads")
    elif command == "serve":
        from . import investigation
        investigation.serve_main(remaining, prog="chromo serve")
    elif command == "investigate":
        from . import investigation
        investigation.main(remaining, prog="chromo investigate")
    elif command == "workflow":
        workflow.main(remaining, prog="chromo workflow")
    else:
        parser.error(f"unknown command: {command}")


if __name__ == "__main__":
    main()
