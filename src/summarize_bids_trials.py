#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
bids_trials_summary.py

Walk a BIDS dataset and, for specified task names, summarize the number of trials
per `events.tsv`. Trial counting is constrained by the set of keys defined in
`trial_type.Levels` from the corresponding `events.json` sidecar (either at the
file, task, or directory level, following a priority order).

Outputs a table with columns: subject, session, task, run, trial_number.
Prints to stdout and optionally saves to a file (.tsv or .csv).

Usage: Edit the defaults in the "User-configurable defaults" section below,
then run this script without command-line arguments.
"""

from pathlib import Path
import sys
import json
from typing import Dict, List, Optional, Set
import pandas as pd
import bids_config as config

# ============================================================
# User-configurable defaults (edit these as needed)
# ============================================================
DATASET_ROOT = Path(config.DEFAULT_BIDS_ROOT)  # Directory containing dataset_description.json
TASKS = ["pressing", "listening", 'sep', 'reaching']                  # Task names to process
OUT_PATH: Optional[Path] = DATASET_ROOT / "derivatives" / "summary" / "task_summary.tsv"
MODALITY = "ieeg"                             # Modality subdirectory (e.g., "ieeg", "eeg", "meg", "func")
# ============================================================


def extract_bids_entities(stem: str) -> Dict[str, str]:
    """
    Parse BIDS entities from a filename stem (no suffix): sub, ses, task, run.
    Missing entities are returned as empty strings.
    """
    parts = stem.split("_")
    ent = {"subject": "", "session": "", "task": "", "run": ""}
    for p in parts:
        if p.startswith("sub-"):
            ent["subject"] = p[len("sub-"):]
        elif p.startswith("ses-"):
            ent["session"] = p[len("ses-"):]
        elif p.startswith("task-"):
            ent["task"] = p[len("task-"):]
        elif p.startswith("run-"):
            ent["run"] = p[len("run-"):]
    return ent


def candidate_events_json_paths(tsv_path: Path, dataset_root: Path, task: str) -> List[Path]:
    """
    Build an ordered list of candidate events.json sidecars for a given events.tsv.
    Priority:
      1) File-level (same basename): ..._events.json
      2) Task-level: task-<task>_events.json (search current directory upward to dataset root)
      3) Directory-level fallback: events.json (search current directory upward to dataset root)
    """
    candidates: List[Path] = []

    # 1) file-level sidecar
    candidates.append(tsv_path.with_suffix(".json"))

    # Prepare the chain of directories to search upwards
    dirs_to_search: List[Path] = []
    cur = tsv_path.parent
    while True:
        dirs_to_search.append(cur)
        if cur.resolve() == dataset_root.resolve():
            break
        if cur.parent == cur:
            break
        cur = cur.parent

    # 2) task-level sidecar
    for d in dirs_to_search:
        candidates.append(d / f"task-{task}_events.json")

    # 3) directory-level fallback named "events.json"
    for d in dirs_to_search:
        candidates.append(d / "events.json")

    # De-duplicate while preserving order
    seen = set()
    uniq: List[Path] = []
    for c in candidates:
        if c not in seen:
            seen.add(c)
            uniq.append(c)
    return uniq


def load_trial_levels_from_json(json_path: Path) -> Optional[Set[str]]:
    """
    Load the set of keys from trial_type.Levels in events.json.
    Returns None if the field is missing or the JSON cannot be read.
    Supports two common structures:
      1) Top-level "trial_type" with "Levels" keys.
      2) Under "columns" -> "trial_type" -> "Levels".
    """
    try:
        with open(json_path, "r", encoding="utf-8") as f:
            meta = json.load(f)
    except Exception:
        return None

    # 1) top-level trial_type
    if isinstance(meta, dict) and "trial_type" in meta:
        tt = meta["trial_type"]
        if isinstance(tt, dict) and "Levels" in tt and isinstance(tt["Levels"], dict):
            return set(tt["Levels"].keys())

    # 2) columns -> trial_type -> Levels
    if isinstance(meta, dict) and "columns" in meta and isinstance(meta["columns"], dict):
        cols = meta["columns"].get("trial_type", {})
        if isinstance(cols, dict) and "Levels" in cols and isinstance(cols["Levels"], dict):
            return set(cols["Levels"].keys())

    return None


def find_trial_levels_for_tsv(tsv_path: Path, dataset_root: Path, task: str) -> Optional[Set[str]]:
    """
    For a given events.tsv, search candidate events.json files by priority and return the trial levels.
    """
    for cand in candidate_events_json_paths(tsv_path, dataset_root, task):
        if cand.is_file():
            levels = load_trial_levels_from_json(cand)
            if levels:
                return levels
    return None


def summarize_trials_for_tasks(dataset_root: Path, modality: str, tasks: List[str]) -> pd.DataFrame:
    """
    Within the given dataset (and modality), iterate all *_events.tsv files whose task is in `tasks`.
    Count trials using the set of levels defined by the matching events.json.
    Returns a summary DataFrame.
    """
    dataset_root = dataset_root.resolve()
    results: List[Dict[str, str]] = []

    # Robust approach: first lock onto the modality directory, then search for *_events.tsv
    for modality_dir in dataset_root.rglob(modality):
        if not modality_dir.is_dir():
            continue
        for tsv_path in modality_dir.rglob("*_events.tsv"):
            stem = tsv_path.stem  # filename without extension
            ent = extract_bids_entities(stem)
            task_name = ent.get("task", "")

            if task_name == "" or task_name not in tasks:
                continue

            # Find trial levels
            levels = find_trial_levels_for_tsv(tsv_path, dataset_root, task_name)
            if not levels:
                print(
                    f"[WARN] Could not find valid trial_type.Levels for {tsv_path}; setting trial_number to 0.",
                    file=sys.stderr,
                )
                trial_number = 0
            else:
                # Read events.tsv and filter by trial_type levels
                try:
                    df = pd.read_csv(tsv_path, sep="\t", dtype=str, na_filter=False)
                except Exception as e:
                    print(f"[WARN] Failed to read {tsv_path}: {e}. Setting trial_number to 0.", file=sys.stderr)
                    trial_number = 0
                else:
                    if "trial_type" not in df.columns:
                        print(f"[WARN] {tsv_path} lacks a 'trial_type' column; setting trial_number to 0.", file=sys.stderr)
                        trial_number = 0
                    else:
                        trial_number = int(df["trial_type"].isin(levels).sum())

            results.append(
                {
                    "subject": ent.get("subject", ""),
                    "session": ent.get("session", ""),
                    "task": task_name,
                    "run": ent.get("run", ""),
                    "trial_number": trial_number,
                    "events_tsv": str(tsv_path.relative_to(dataset_root)),
                }
            )

    # Sort by subject, session, task, run for readability
    df_out = pd.DataFrame(results, columns=["subject", "session", "task", "run", "trial_number", "events_tsv"])
    if not df_out.empty:
        df_out = df_out.sort_values(["subject", "session", "task", "run"], na_position="last").reset_index(drop=True)
    return df_out


def main():
    root = DATASET_ROOT
    tasks = TASKS
    modality = MODALITY
    out_path = OUT_PATH

    if not (root / "dataset_description.json").exists():
        print(f"[WARN] dataset_description.json not found under {root}. Will attempt to continue.", file=sys.stderr)

    df = summarize_trials_for_tasks(dataset_root=root, modality=modality, tasks=tasks)

    if df.empty:
        print("[INFO] No matching events.tsv found (or no trials meeting the criteria).")
    else:
        # Print to stdout
        print(df[["subject", "session", "task", "run", "trial_number"]].to_string(index=False))

    # Optional file output
    if out_path:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        if out_path.suffix.lower() == ".csv":
            df.to_csv(out_path, index=False)
        else:
            # Default to TSV
            df.to_csv(out_path, index=False, sep="\t")
        print(f"[OK] Summary saved to {out_path}", file=sys.stderr)


if __name__ == "__main__":
    main()
