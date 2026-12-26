"""Reorganize AToM-OpenMM replica .csv and .xtc data by stateid (s0, s1, ...) ordered by timestamp."""

import argparse
from collections import defaultdict
import os
import sys
import numpy as np
import pandas as pd
from openmm.app.internal.xtc_utils import read_xtc, xtc_write_frame

from atom_openmm.out_to_csv import find_replica_datafiles, find_replica_dirs


def _infer_jobname_from_csv_rundir(rundir):
    """Infer job basename from ``r0/*.csv`` inside ``rundir``."""
    r0_dir = os.path.join(rundir, "r0")
    if os.path.isdir(r0_dir):
        csv_files = sorted(f for f in os.listdir(r0_dir) if f.endswith(".csv"))
        if len(csv_files) == 1:
            return os.path.splitext(csv_files[0])[0]
        if len(csv_files) > 1:
            raise ValueError(
                f"Multiple .csv files found in {r0_dir}: {csv_files}. Specify --jobname explicitly."
            )
    raise FileNotFoundError(
        f"Could not infer jobname from {r0_dir}/*.csv. Specify --jobname explicitly."
    )


def _pair_replica_xtc_frames(df, replicaid, xtc_path):
    """Pair each frame in ``xtc_path`` with its matching row in ``df`` by exact ``mdsteps``.

    Returns a list of tuples:
    ``(stateid, sort_time, step, replicaid, occ, coords_f32, box_f32)``.
    """
    coords, boxes, xtc_times, xtc_steps = read_xtc(xtc_path.encode("utf-8"))
    nframes = len(xtc_steps)

    # Index DataFrame rows by mdsteps, preserving row order for repeated steps after restarts
    rows_by_step = defaultdict(list)
    has_time = "time" in df.columns
    for row_idx in range(len(df)):
        step_val = int(df["mdsteps"].iat[row_idx])
        sid_val = int(round(df["stateid"].iat[row_idx]))
        time_val = float(df["time"].iat[row_idx]) if has_time else float("nan")
        rows_by_step[step_val].append((sid_val, time_val))

    seen_step = defaultdict(int)
    paired = []
    unmatched = 0

    for j in range(nframes):
        step = int(xtc_steps[j])
        xtc_time = float(xtc_times[j])
        matches = rows_by_step.get(step)
        if not matches:
            unmatched += 1
            continue

        occ = seen_step[step]
        seen_step[step] = occ + 1
        if occ >= len(matches):
            occ = len(matches) - 1
        sid_val, csv_time = matches[occ]
        frame_time = csv_time if np.isfinite(csv_time) else xtc_time

        frame_coords = np.ascontiguousarray(coords[:, :, j], dtype=np.float32)
        frame_box = np.ascontiguousarray(boxes[:, :, j], dtype=np.float32)
        paired.append((sid_val, frame_time, step, replicaid, occ, frame_coords, frame_box))

    return paired, unmatched


def sort_rundir_by_state(
    rundir=".",
    jobname=None,
    outdir=None,
    states=None,
    skip_xtc=False,
    overwrite=False,
):
    """Reorganize replica ``r*/<jobname>.{csv,xtc}`` into ``s*/<jobname>.{csv,xtc}`` by ``stateid``.

    Within each state folder ``s0``, ``s1``, ..., both ``.csv`` rows and ``.xtc`` frames
    are ordered by timestamp (``time``, ``mdsteps``, ``replicaid``).

    Parameters
    ----------
    rundir : str, default "."
        Simulation directory containing replica folders ``r0``, ``r1``, ...
    jobname : str, optional
        Job basename. Auto-detected from ``r0/*.csv`` if omitted.
    outdir : str, optional
        Destination directory where ``s0``, ``s1``, ... folders are created.
        Defaults to ``rundir``.
    states : iterable of int, optional
        Optional subset of state IDs to write. Defaults to all observed states.
    skip_xtc : bool, default False
        If True, only write state-sorted ``.csv`` files and skip ``.xtc`` trajectories.
    overwrite : bool, default False
        Whether to overwrite existing ``s*/<jobname>.csv`` and ``s*/<jobname>.xtc`` files.

    Returns
    -------
    dict[int, dict]
        Summary dictionary keyed by ``stateid`` with keys ``dir``, ``csv``, ``xtc``,
        ``n_samples``, and ``n_frames``.
    """
    if not os.path.isdir(rundir):
        raise NotADirectoryError(f"Run directory does not exist: {rundir}")

    if jobname is None:
        jobname = _infer_jobname_from_csv_rundir(rundir)

    csv_files = find_replica_datafiles(rundir, jobname)
    replica_dirs = find_replica_dirs(rundir)
    dest_root = rundir if outdir is None else outdir
    os.makedirs(dest_root, exist_ok=True)

    dfs = []
    frames_by_state = defaultdict(list)
    total_unmatched = 0

    for rid, (rdir, csv_path) in enumerate(zip(replica_dirs, csv_files)):
        df = pd.read_csv(csv_path)
        if "stateid" not in df.columns or "mdsteps" not in df.columns:
            raise ValueError(
                f"Replica CSV {csv_path} must contain 'mdsteps' and 'stateid' columns."
            )
        df = df.copy()
        # Insert replicaid right after time (or mdsteps) for full provenance
        insert_pos = 2 if "time" in df.columns else 1
        df.insert(insert_pos, "replicaid", rid)
        dfs.append(df)

        if not skip_xtc:
            xtc_path = os.path.join(rdir, f"{jobname}.xtc")
            if os.path.isfile(xtc_path) and os.path.getsize(xtc_path) > 0:
                paired, unmatched = _pair_replica_xtc_frames(df, rid, xtc_path)
                total_unmatched += unmatched
                for item in paired:
                    frames_by_state[item[0]].append(item)

    if total_unmatched > 0:
        print(
            f"Warning: {total_unmatched} XTC frame(s) could not be matched to any CSV mdsteps row.",
            file=sys.stderr,
        )

    all_df = pd.concat(dfs, ignore_index=True)
    all_df["stateid"] = all_df["stateid"].round().astype(np.int64)
    all_df["mdsteps"] = all_df["mdsteps"].round().astype(np.int64)
    all_df["replicaid"] = all_df["replicaid"].astype(np.int64)
    if "direction" in all_df.columns:
        all_df["direction"] = all_df["direction"].round().astype(np.int64)

    observed_states = sorted(int(s) for s in all_df["stateid"].unique())
    if states is not None:
        target_states = sorted(int(s) for s in set(states))
    else:
        target_states = observed_states

    # Check for existing target files before modifying anything
    if not overwrite:
        for sid in target_states:
            sdir = os.path.join(dest_root, f"s{sid}")
            target_csv = os.path.join(sdir, f"{jobname}.csv")
            target_xtc = os.path.join(sdir, f"{jobname}.xtc")
            if os.path.exists(target_csv):
                raise FileExistsError(
                    f"Target CSV already exists: {target_csv}. Pass --overwrite / overwrite=True to replace."
                )
            if not skip_xtc and frames_by_state.get(sid) and os.path.exists(target_xtc):
                raise FileExistsError(
                    f"Target XTC already exists: {target_xtc}. Pass --overwrite / overwrite=True to replace."
                )

    has_valid_time = "time" in all_df.columns and all_df["time"].notna().all()
    sort_cols = ["time", "mdsteps", "replicaid"] if has_valid_time else ["mdsteps", "replicaid"]

    summary = {}
    for sid in target_states:
        sdir = os.path.join(dest_root, f"s{sid}")
        os.makedirs(sdir, exist_ok=True)

        state_df = all_df.loc[all_df["stateid"] == sid].sort_values(
            by=sort_cols, kind="mergesort"
        )
        target_csv = os.path.join(sdir, f"{jobname}.csv")
        state_df.to_csv(target_csv, index=False, float_format="%.6f")

        target_xtc = None
        state_frames = frames_by_state.get(sid, [])
        if not skip_xtc and state_frames:
            # Sort frames by the exact same timestamp order as the CSV
            state_frames.sort(key=lambda item: (item[1], item[2], item[3], item[4]))
            target_xtc = os.path.join(sdir, f"{jobname}.xtc")
            if os.path.exists(target_xtc):
                os.remove(target_xtc)
            xtc_bytes = target_xtc.encode("utf-8")
            for _, frame_time, step, _, _, frame_coords, frame_box in state_frames:
                xtc_write_frame(
                    xtc_bytes,
                    frame_coords,
                    frame_box,
                    np.float32(frame_time),
                    np.int32(step),
                )

        summary[sid] = {
            "dir": sdir,
            "csv": target_csv,
            "xtc": target_xtc,
            "n_samples": len(state_df),
            "n_frames": len(state_frames) if not skip_xtc else 0,
        }

    return summary


def build_parser():
    parser = argparse.ArgumentParser(
        description=(
            "Reorganize AToM-OpenMM replica directories (r0, r1, ...) into state-sorted "
            "directories (s0, s1, ...) with .csv and .xtc files ordered by timestamp."
        )
    )
    parser.add_argument(
        "rundir",
        nargs="?",
        default=".",
        help="Simulation run directory containing r0, r1, ... (default: '.').",
    )
    parser.add_argument(
        "--jobname",
        type=str,
        default=None,
        help="Job basename (auto-detected from r0/*.csv if omitted).",
    )
    parser.add_argument(
        "--outdir",
        type=str,
        default=None,
        help="Output directory where s0, s1, ... folders are created (default: rundir).",
    )
    parser.add_argument(
        "--states",
        type=int,
        nargs="+",
        default=None,
        help="Optional list of state IDs to extract (default: all observed states).",
    )
    parser.add_argument(
        "--skip-xtc",
        action="store_true",
        help="Only sort .csv files and skip writing .xtc trajectories.",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite existing s*/<jobname>.csv and s*/<jobname>.xtc files.",
    )
    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)

    summary = sort_rundir_by_state(
        rundir=args.rundir,
        jobname=args.jobname,
        outdir=args.outdir,
        states=args.states,
        skip_xtc=args.skip_xtc,
        overwrite=args.overwrite,
    )
    total_samples = sum(info["n_samples"] for info in summary.values())
    total_frames = sum(info["n_frames"] for info in summary.values())
    dest = args.outdir if args.outdir is not None else args.rundir
    print(
        f"Wrote {len(summary)} state directories ({total_samples} CSV samples, "
        f"{total_frames} XTC frames) in {dest}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())

