"""Command line interface."""

from __future__ import annotations

import argparse
import json
import logging
import sys
from collections import Counter
from pathlib import Path

from .config import load_config
from .grouping import definition_evidence
from .io import read_input
from .muscle import MUSCLE_VERSION, install_muscle, uses_default_muscle
from .pipeline import run


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="clonodefs",
        description="Assign AIRR B-cell receptor rearrangements to clones and clonotypes.",
    )
    parser.add_argument(
        "--install-tools",
        action="store_true",
        help="install the default MUSCLE 5 in this virtual environment when needed",
    )
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("setup", help="install MUSCLE in the local virtual environment")
    commands = {
        "validate": "Check the input and report eligibility for the selected definition",
        "run": "Assign clones and clonotypes and write the results",
    }
    for command, description in commands.items():
        p = sub.add_parser(command, help=description, description=description)
        p.add_argument("config", type=Path, help="TOML analysis configuration file")
        if command == "run":
            p.add_argument(
                "--output", type=Path, required=True, help="new results directory"
            )
            p.add_argument(
                "--quiet",
                action="store_true",
                help="show only the final result and errors",
            )
    args = parser.parse_args(argv)
    try:
        if args.command == "setup":
            logging.basicConfig(level=logging.INFO, format="%(message)s")
            print(f"MUSCLE {MUSCLE_VERSION} is ready at {install_muscle()}")
            return 0
        config = load_config(args.config)
        input_path = Path(config.input.path)
        if not input_path.is_absolute():
            input_path = args.config.resolve().parent / input_path
        if not input_path.is_file():
            raise FileNotFoundError(input_path)
        if args.command == "validate":
            data = read_input(input_path, config.input)
            reasons = Counter(exclusion.reason for exclusion in data.exclusions)
            qualified = 0
            for seq in data.sequences:
                key, reason = definition_evidence(seq, config.clonotype)
                if key is None:
                    reasons[reason] += 1
                else:
                    qualified += 1
            print(
                json.dumps(
                    {
                        "valid": True,
                        "input": str(input_path.resolve()),
                        "input_stats": data.stats,
                        "definition": config.clonotype.definition,
                        "definition_qualified_rows": qualified,
                        "exclusion_reasons": reasons,
                        "config": config.as_dict(),
                    },
                    indent=2,
                )
            )
        else:
            if not args.quiet:
                logging.basicConfig(level=logging.INFO, format="%(message)s")
            if (
                args.install_tools
                and config.tree.enabled
                and config.tree.top_clones
                and config.tree.alignment == "muscle"
                and uses_default_muscle(config.tree)
            ):
                install_muscle()
            manifest = run(config, input_path, args.output)
            print(
                json.dumps(
                    {
                        "output": str(args.output.resolve()),
                        "clone_count": manifest["clone_count"],
                        "clonotype_count": manifest["clonotype_count"],
                        "clone_tables": str(args.output.resolve() / "clones"),
                        "report": str(args.output.resolve() / "run_report.md"),
                    }
                )
            )
        return 0
    except (ValueError, OSError) as exc:
        print(f"clonodefs: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
