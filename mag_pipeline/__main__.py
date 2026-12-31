"""CLI entry point: `python -m mag_pipeline <command> ...` (run from the prFBA directory).

Each stage module registers its own subcommands through add_cli(subparsers); a module that is
missing or fails to import is reported and skipped, so one broken stage never hides the rest.
"""
import argparse
import importlib
import sys

STAGE_MODULES = ("synth", "contig_audit", "qc", "refine", "recruit", "fragments", "cluster", "greedy",
                 "cluster_merge", "cluster_reads", "cluster_pool", "clearinghouse", "novel_db", "pipeline", "rfmerge", "adopted")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m mag_pipeline", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    broken = {}
    for name in STAGE_MODULES:
        try:
            mod = importlib.import_module(f"mag_pipeline.{name}")
        except ModuleNotFoundError as exc:
            if exc.name == f"mag_pipeline.{name}":
                continue                      # stage not written yet
            broken[name] = exc
            continue
        except Exception as exc:              # noqa: BLE001 - report, keep the other stages
            broken[name] = exc
            continue
        if hasattr(mod, "add_cli"):
            mod.add_cli(sub)
    for name, exc in broken.items():
        print(f"[magp] stage module {name} failed to import: {type(exc).__name__}: {exc}",
              file=sys.stderr)
    a = ap.parse_args(argv)
    a.fn(a)
    return 0


if __name__ == "__main__":
    sys.exit(main() or 0)
