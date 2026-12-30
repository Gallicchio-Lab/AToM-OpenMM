"""CSV schema, readers, and legacy .out-to-.csv conversion utilities for AToM-OpenMM."""

import argparse
import os
import re
import sys
import numpy as np
import pandas as pd

from atom_openmm.utils.config import parse_config

REPLICA_DIR_RE = re.compile(r"^r(\d+)$")

TRE_LEGACY_COLUMNS = (
    "stateid",
    "temperature",
    "potE",
)

ATM_LEGACY_COLUMNS = (
    "stateid",
    "temperature",
    "direction",
    "lambda1",
    "lambda2",
    "alpha",
    "u0",
    "w0",
    "potE",
    "pertE",
    "biasE",
)

ATM_MULTISOFTPLUS_LEGACY_COLUMNS = (
    "stateid",
    "temperature",
    "direction",
    "lambda1",
    "lambda2",
    "lambda3",
    "alpha",
    "u0",
    "u1",
    "w0",
    "potE",
    "pertE",
    "biasE",
)

LEGACY_COLUMNS_BY_WIDTH = {
    len(TRE_LEGACY_COLUMNS): TRE_LEGACY_COLUMNS,
    len(ATM_LEGACY_COLUMNS): ATM_LEGACY_COLUMNS,
    len(ATM_MULTISOFTPLUS_LEGACY_COLUMNS): ATM_MULTISOFTPLUS_LEGACY_COLUMNS,
}

TRE_CSV_COLUMNS = ("mdsteps", "time") + TRE_LEGACY_COLUMNS
ATM_CSV_COLUMNS = ("mdsteps", "time") + ATM_LEGACY_COLUMNS
ATM_MULTISOFTPLUS_CSV_COLUMNS = ("mdsteps", "time") + ATM_MULTISOFTPLUS_LEGACY_COLUMNS


def find_replica_dirs(rundir):
    """Return sorted replica directories (r0, r1, ...) inside ``rundir``."""
    replicas = []
    for entry in os.listdir(rundir):
        match = REPLICA_DIR_RE.match(entry)
        if match:
            full_path = os.path.join(rundir, entry)
            if os.path.isdir(full_path):
                replicas.append((int(match.group(1)), full_path))
    replicas.sort(key=lambda item: item[0])
    return [path for _, path in replicas]


def infer_jobname_from_csv_rundir(rundir):
    """Infer job basename from ``r0/<jobname>.csv`` inside ``rundir``."""
    r0_dir = os.path.join(rundir, "r0")
    if os.path.isdir(r0_dir):
        csv_files = sorted(f for f in os.listdir(r0_dir) if f.endswith(".csv"))
        if len(csv_files) == 1:
            return os.path.splitext(csv_files[0])[0]
        if len(csv_files) > 1:
            raise ValueError(
                f"Multiple .csv files found in {r0_dir}: {csv_files}. Specify --jobname explicitly."
            )
        out_files = sorted(f for f in os.listdir(r0_dir) if f.endswith(".out"))
        if out_files:
            raise FileNotFoundError(
                f"No .csv files found in {r0_dir} (found legacy .out files: {out_files}). "
                f"Convert them first with: atm_out_to_csv {rundir}"
            )
    raise FileNotFoundError(
        f"Could not infer jobname from {r0_dir}/*.csv. Specify --jobname explicitly."
    )


def find_replica_datafiles(rundir, jobname):
    """Locate replica ``.csv`` output files in ``rundir`` for ``jobname``.

    Returns
    -------
    list[str]
        Ordered list of ``r{i}/<jobname>.csv`` file paths.
    """
    replica_dirs = find_replica_dirs(rundir)
    if not replica_dirs:
        raise FileNotFoundError(f"No replica directories (r0, r1, ...) found in {rundir}")

    nstates = len(replica_dirs)
    csv_files = [os.path.join(rundir, f"r{i}", f"{jobname}.csv") for i in range(nstates)]

    if all(os.path.isfile(p) for p in csv_files):
        return csv_files

    out_files = [os.path.join(rundir, f"r{i}", f"{jobname}.out") for i in range(nstates)]
    if any(os.path.isfile(p) for p in out_files):
        raise FileNotFoundError(
            f"Missing replica .csv files for '{jobname}' in {rundir} "
            f"(found legacy .out files). Convert them first with: atm_out_to_csv {rundir}"
        )

    missing_csv = [p for p in csv_files if not os.path.isfile(p)]
    raise FileNotFoundError(
        f"Missing replica .csv files for '{jobname}' in {rundir}: {missing_csv[:3]}"
    )


def read_legacy_out_dataframe(filepath):
    """Read a legacy whitespace-separated AToM-OpenMM ``.out`` file into a DataFrame."""
    first_data_line = None
    with open(filepath, "r", encoding="utf-8") as handle:
        for line in handle:
            stripped = line.strip()
            if stripped:
                first_data_line = stripped
                break

    if first_data_line is None:
        raise ValueError(f"Legacy .out file is empty: {filepath}")

    ncolumns = len(first_data_line.split())
    if ncolumns not in LEGACY_COLUMNS_BY_WIDTH:
        raise ValueError(
            f"Invalid number of columns ({ncolumns}) in legacy data file {filepath}; "
            f"expected one of {sorted(LEGACY_COLUMNS_BY_WIDTH.keys())}."
        )
    columns = list(LEGACY_COLUMNS_BY_WIDTH[ncolumns])
    return pd.read_csv(filepath, sep=r"\s+", header=None, names=columns, index_col=False)


def load_timing_from_config(rundir, jobname=None, config_file=None):
    """Read ``(PRNT_FREQUENCY, TIME_STEP)`` from a run configuration file if available."""
    candidates = []
    if config_file is not None:
        cfg_path = config_file if os.path.isabs(config_file) else os.path.join(rundir, config_file)
        if not os.path.isfile(cfg_path):
            raise FileNotFoundError(f"Specified config file does not exist: {cfg_path}")
        candidates.append(cfg_path)
    else:
        if jobname:
            for ext in (".yaml", ".yml", ".json", ".cntl"):
                candidates.append(os.path.join(rundir, f"{jobname}{ext}"))
                candidates.append(os.path.join(rundir, f"{jobname}_asyncre{ext}"))
        for entry in sorted(os.listdir(rundir)):
            if entry.endswith((".yaml", ".yml", ".json", ".cntl")):
                path = os.path.join(rundir, entry)
                if path not in candidates:
                    candidates.append(path)

    for path in candidates:
        if not os.path.isfile(path):
            continue
        try:
            keywords = parse_config(path)
        except Exception:
            continue
        if not isinstance(keywords, dict):
            continue
        if jobname and keywords.get("BASENAME") and keywords.get("BASENAME") != jobname:
            continue
        prnt_freq = keywords.get("PRNT_FREQUENCY")
        time_step = keywords.get("TIME_STEP")
        if prnt_freq is not None or time_step is not None:
            return (
                int(prnt_freq) if prnt_freq is not None else None,
                float(time_step) if time_step is not None else None,
            )

    return None, None


def convert_out_file_to_csv(
    out_path,
    csv_path=None,
    prnt_frequency=None,
    time_step=None,
    overwrite=False,
):
    """Convert a single legacy whitespace-separated ``.out`` file into ``.csv`` with header.

    Parameters
    ----------
    out_path : str
        Path to the legacy ``.out`` file.
    csv_path : str, optional
        Output ``.csv`` file path. Defaults to replacing the ``.out`` suffix with ``.csv``.
    prnt_frequency : int, optional
        Number of MD steps between output samples (``PRNT_FREQUENCY``). If omitted,
        ``mdsteps`` is populated with 1-based sample indices (``1, 2, ...``).
    time_step : float, optional
        MD integration time step in picoseconds (``TIME_STEP``). Used together with
        ``prnt_frequency`` to populate the ``time`` column in picoseconds.
    overwrite : bool, default False
        Whether to overwrite an existing ``csv_path``.

    Returns
    -------
    str
        Path to the written CSV file.
    """
    if not os.path.isfile(out_path):
        raise FileNotFoundError(f"Legacy .out file not found: {out_path}")

    if csv_path is None:
        root, ext = os.path.splitext(out_path)
        csv_path = f"{root}.csv" if ext == ".out" else f"{out_path}.csv"

    if os.path.exists(csv_path) and not overwrite:
        raise FileExistsError(
            f"Target CSV file already exists: {csv_path}. Pass overwrite=True / --overwrite to replace."
        )

    df = read_legacy_out_dataframe(out_path)
    n_rows = len(df)

    if prnt_frequency is not None:
        mdsteps = np.arange(1, n_rows + 1, dtype=np.int64) * int(prnt_frequency)
    else:
        mdsteps = np.arange(1, n_rows + 1, dtype=np.int64)

    if prnt_frequency is not None and time_step is not None:
        sim_time = mdsteps.astype(np.float64) * float(time_step)
    else:
        sim_time = np.full(n_rows, np.nan, dtype=np.float64)

    df.insert(0, "time", sim_time)
    df.insert(0, "mdsteps", mdsteps)

    df["stateid"] = df["stateid"].round().astype(np.int64)
    if "direction" in df.columns:
        df["direction"] = df["direction"].round().astype(np.int64)

    df.to_csv(csv_path, index=False, float_format="%.6f")
    return csv_path


def _infer_jobname_from_rundir(rundir, config_file=None):
    """Infer jobname from config file or ``r0/*.out`` inside ``rundir``."""
    if config_file is not None:
        cfg_path = config_file if os.path.isabs(config_file) else os.path.join(rundir, config_file)
        keywords = parse_config(cfg_path)
        if keywords.get("BASENAME"):
            return str(keywords["BASENAME"])

    r0_dir = os.path.join(rundir, "r0")
    if os.path.isdir(r0_dir):
        out_files = sorted(f for f in os.listdir(r0_dir) if f.endswith(".out"))
        if len(out_files) == 1:
            return os.path.splitext(out_files[0])[0]
        if len(out_files) > 1:
            raise ValueError(
                f"Multiple .out files found in {r0_dir}: {out_files}. Specify --jobname explicitly."
            )

    raise FileNotFoundError(
        f"Could not infer jobname from {rundir}. Specify --jobname explicitly."
    )


def convert_rundir_out_to_csv(
    rundir,
    jobname=None,
    config_file=None,
    prnt_frequency=None,
    time_step=None,
    overwrite=False,
    remove_out=False,
):
    """Convert all legacy ``r*/<jobname>.out`` files in a run directory to ``.csv``.

    Returns
    -------
    list[str]
        List of generated ``.csv`` file paths.
    """
    if not os.path.isdir(rundir):
        raise NotADirectoryError(f"Run directory does not exist: {rundir}")

    replica_dirs = find_replica_dirs(rundir)
    if not replica_dirs:
        raise FileNotFoundError(f"No replica directories (r0, r1, ...) found in {rundir}")

    if jobname is None:
        jobname = _infer_jobname_from_rundir(rundir, config_file=config_file)

    cfg_prnt, cfg_dt = load_timing_from_config(rundir, jobname=jobname, config_file=config_file)
    eff_prnt = prnt_frequency if prnt_frequency is not None else cfg_prnt
    eff_dt = time_step if time_step is not None else cfg_dt

    written = []
    for rdir in replica_dirs:
        out_path = os.path.join(rdir, f"{jobname}.out")
        if not os.path.isfile(out_path):
            raise FileNotFoundError(f"Missing legacy .out file: {out_path}")
        csv_path = os.path.join(rdir, f"{jobname}.csv")
        convert_out_file_to_csv(
            out_path,
            csv_path=csv_path,
            prnt_frequency=eff_prnt,
            time_step=eff_dt,
            overwrite=overwrite,
        )
        written.append(csv_path)

    if remove_out:
        for rdir in replica_dirs:
            os.remove(os.path.join(rdir, f"{jobname}.out"))

    return written


def build_parser():
    parser = argparse.ArgumentParser(
        description=(
            "Convert legacy whitespace-separated AToM-OpenMM replica .out files "
            "into .csv files with headers (mdsteps, time, stateid, ...)."
        )
    )
    parser.add_argument(
        "path",
        nargs="?",
        default=".",
        help="Path to a simulation run directory (containing r0, r1, ...) or a single .out file (default: '.').",
    )
    parser.add_argument(
        "--jobname",
        type=str,
        default=None,
        help="Job basename when converting a run directory (auto-detected from r0/*.out if omitted).",
    )
    parser.add_argument(
        "--config",
        type=str,
        default=None,
        help="Optional configuration file (.yaml/.json/.cntl) to read PRNT_FREQUENCY and TIME_STEP.",
    )
    parser.add_argument(
        "--output",
        type=str,
        default=None,
        help="Output .csv path (only valid when converting a single .out file).",
    )
    parser.add_argument(
        "--prnt-frequency",
        type=int,
        default=None,
        help="Override PRNT_FREQUENCY (MD steps per output sample) for computing mdsteps and time.",
    )
    parser.add_argument(
        "--time-step",
        type=float,
        default=None,
        help="Override TIME_STEP in picoseconds for computing simulation time.",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite existing .csv files.",
    )
    parser.add_argument(
        "--remove-out",
        action="store_true",
        help="Remove original .out files after successful conversion.",
    )
    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)

    target = args.path
    if os.path.isfile(target):
        csv_path = convert_out_file_to_csv(
            target,
            csv_path=args.output,
            prnt_frequency=args.prnt_frequency,
            time_step=args.time_step,
            overwrite=args.overwrite,
        )
        if args.remove_out:
            os.remove(target)
        print(f"Converted {target} -> {csv_path}")
        return 0

    if args.output is not None:
        parser.error("--output can only be used when converting a single .out file.")

    written = convert_rundir_out_to_csv(
        target,
        jobname=args.jobname,
        config_file=args.config,
        prnt_frequency=args.prnt_frequency,
        time_step=args.time_step,
        overwrite=args.overwrite,
        remove_out=args.remove_out,
    )
    print(f"Converted {len(written)} replica .out files to .csv in {target}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

