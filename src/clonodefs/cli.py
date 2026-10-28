"""Command line interface."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

from .config import load_config
from .grouping import definition_key
from .io import read_airr
from .pipeline import run


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="clonodefs")
    sub = parser.add_subparsers(dest="command", required=True)
    for command in ("validate", "run"):
        p = sub.add_parser(command)
        p.add_argument("config", type=Path)
        if command == "run":
            p.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        config = load_config(args.config)
        input_path = Path(config.input.path)
        if not input_path.is_absolute():
            input_path = args.config.resolve().parent / input_path
        if not input_path.is_file():
            raise FileNotFoundError(input_path)
        if args.command == "validate":
            sequences, _, stats = read_airr(input_path, config.input)
            if not sequences:
                raise ValueError("No sequences remain after input validation")
            qualified = sum(
                definition_key(seq, config.clonotype.definition) is not None
                for seq in sequences
            )
            if not qualified:
                raise ValueError(
                    f"No sequences qualify for {config.clonotype.definition}"
                )
            print(
                json.dumps(
                    {
                        "valid": True,
                        "input": str(input_path.resolve()),
                        "input_stats": stats,
                        "definition": config.clonotype.definition,
                        "definition_qualified_rows": qualified,
                        "config": config.as_dict(),
                    },
                    indent=2,
                )
            )
        else:
            manifest = run(config, input_path, args.output)
            print(
                json.dumps(
                    {
                        "output": str(args.output.resolve()),
                        "clone_count": manifest["clone_count"],
                        "clonotype_count": manifest["clonotype_count"],
                        "clone_tables": str(args.output.resolve() / "clones"),
                    }
                )
            )
        return 0
    except (ValueError, OSError) as exc:
        print(f"clonodefs: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
