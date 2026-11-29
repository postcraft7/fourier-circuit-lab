"""Evaluate the source host's frozen Good–Thomas choices against the target host's strong control."""
import argparse
import json
from pathlib import Path
from statistics import median

from upstream_study import summarize


def transfer(source, target):
    # These rebuild both summaries from hash-checked, complete raw blocks.
    prior = summarize(source)
    local = summarize(target)
    fields = ("n", "bits", "cpu", "algorithm", "direction")
    identity = ("method", "first", "second", "layout")

    def key(row, names):
        return tuple(row[name] for name in names)

    def relevant(row):
        return row["suite"] == "coprime" and row["algorithm"] == "newton8"

    selected = {key(r, fields): r for r in local["heldout"] if relevant(r)}
    observations = {key(r, fields + identity): r["process_ns"] for r in local["results"] if relevant(r)}
    results = []
    for candidate in prior["heldout"]:
        if not relevant(candidate):
            continue
        group = key(candidate, fields)
        choice = selected[group]
        target_control = observations[(*group, choice["selected_control_method"], 0, 0, "current")]
        frozen = observations[(*group, *key(candidate, identity))]
        trials = choice["validation_trials"]
        ratios = [target_control[t] / frozen[t] for t in trials]
        results.append({**dict(zip(fields, group)), **dict(zip(identity, key(candidate, identity))),
                        "source_speedup": candidate["validation_speedup_vs_selected_control"],
                        "source_wins": candidate["validation_wins_vs_selected_control"],
                        "target_control": choice["selected_control_cpu"], "target_trials": trials,
                        "target_control_ns": median(target_control[t] for t in trials),
                        "target_frozen_ns": median(frozen[t] for t in trials),
                        "target_speedups": ratios, "target_speedup": median(ratios),
                        "target_reselected_speedup": choice["validation_speedup_vs_selected_control"]})
    return {"source_revision": prior["measurement_revision"], "target_revision": local["measurement_revision"],
            "source": source.name, "target": target.name, "cases": results}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("target", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    content = json.dumps(transfer(args.source, args.target), indent=2) + "\n"
    if args.verify:
        if args.output.read_text() != content:
            raise SystemExit("saved comparison differs from the raw archives")
    else:
        with args.output.open("x") as f:
            f.write(content)
