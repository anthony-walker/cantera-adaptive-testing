#!/usr/bin/env python
"""Driver for the deeper stored-data analysis package (surf-chem paper).

Run from scripts/surf-journal with the ct-dev interpreter:

    ~/miniforge/envs/ct-dev/bin/python deeper_analysis.py all

Each subcommand imports deeper.<module> and calls its run(). Outputs land in
figures/deeper-*.pdf and analysis-out/.
"""
import argparse
import importlib
import sys

MODULES = ("stepsize", "iters", "threshold", "scaling", "networks", "report")
ALIASES = {"threshold": "threshold_mech"}


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("what", choices=MODULES + ("all",),
                        help="which analysis to run ('all' runs every module, "
                             "report last)")
    args = parser.parse_args()
    try:
        import numpy  # noqa: F401
    except ImportError:
        sys.exit("numpy not found -- run with the ct-dev interpreter: "
                 "~/miniforge/envs/ct-dev/bin/python")
    selected = MODULES if args.what == "all" else (args.what,)
    for name in selected:
        module = importlib.import_module("deeper." + ALIASES.get(name, name))
        print("== deeper: %s ==" % name)
        module.run()


if __name__ == "__main__":
    main()
