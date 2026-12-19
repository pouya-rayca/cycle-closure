"""Fit an edge table or run the matched contamination experiment."""

import argparse
import json
from pathlib import Path

from .inference import analyze
from .study import experiment


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    fit = commands.add_parser("fit", help="read the repository edge-list format")
    fit.add_argument("input", type=Path)
    study = commands.add_parser("study", help="compare Gaussian and Student fits")
    study.add_argument("--seed", type=int, default=827)
    study.add_argument("--repeats", type=int, default=120)
    study.add_argument("--shift", type=float, default=10.0)
    for sub in (fit, study):
        sub.add_argument("--df", type=float, default=4.0)
    args = parser.parse_args()
    try:
        if args.command == "fit":
            data = json.loads(args.input.read_text())
            report = analyze(data, df=args.df)
        else:
            report = experiment(
                seed=args.seed, repeats=args.repeats, shift=args.shift, df=args.df
            )
        print(json.dumps(report, indent=2, allow_nan=False))
    except (OSError, ValueError, TypeError, KeyError, RuntimeError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
