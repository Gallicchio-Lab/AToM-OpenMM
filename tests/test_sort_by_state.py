import os
import numpy as np
import pandas as pd
import pytest
from openmm.app.internal.xtc_utils import read_xtc, xtc_write_frame


def _make_synthetic_rundir(root, jobname="demo"):
    """Create a 3-replica synthetic run with known state swaps and distinct XTC coordinates."""
    header = "mdsteps,time,stateid,temperature,direction,lambda1,lambda2,alpha,u0,w0,potE,pertE,biasE\n"

    # (mdsteps, time, stateid, pertE) per replica; XTC saved at steps 20000 and 40000
    replica_rows = {
        0: [
            (10000, 40.0, 0, 100.0),
            (20000, 80.0, 1, 80.0),   # XTC frame -> state 1
            (30000, 120.0, 2, 50.0),
            (40000, 160.0, 0, 110.0), # XTC frame -> state 0
        ],
        1: [
            (10000, 40.0, 1, 75.0),
            (20000, 80.0, 0, 105.0),  # XTC frame -> state 0
            (30000, 120.0, 1, 78.0),
            (40000, 160.0, 2, 45.0),  # XTC frame -> state 2
        ],
        2: [
            (10000, 40.0, 2, 40.0),
            (20000, 80.0, 2, 42.0),   # XTC frame -> state 2
            (30000, 120.0, 0, 108.0),
            (40000, 160.0, 1, 82.0),  # XTC frame -> state 1
        ],
    }

    natoms = 12
    box = np.eye(3, dtype=np.float32) * 3.0
    expected_coords = {}

    for rid, rows in replica_rows.items():
        rdir = root / f"r{rid}"
        rdir.mkdir(parents=True)
        csv_path = rdir / f"{jobname}.csv"
        xtc_path = rdir / f"{jobname}.xtc"

        with open(csv_path, "w") as handle:
            handle.write(header)
            for step, t_ps, sid, u in rows:
                handle.write(
                    f"{step},{t_ps:.6f},{sid},300.000000,1,0.000000,0.100000,0.100000,110.000000,0.000000,-1000.000000,{u:.6f},0.000000\n"
                )
                if step in (20000, 40000):
                    # Encode (rid, step) uniquely into atomic coordinates
                    val = float(rid * 10 + step // 10000) / 100.0
                    pos = np.full((natoms, 3), val, dtype=np.float32)
                    xtc_write_frame(
                        str(xtc_path).encode("utf-8"),
                        pos,
                        box,
                        np.float32(t_ps),
                        np.int32(step),
                    )
                    expected_coords[(sid, step, rid)] = val

    return expected_coords


def _test_sort_by_state_csv_and_xtc(tmp_path):
    from atom_openmm.sort_by_state import sort_rundir_by_state, main as sort_main

    run_dir = tmp_path / "sim"
    expected_coords = _make_synthetic_rundir(run_dir)

    summary = sort_rundir_by_state(str(run_dir))
    assert sorted(summary.keys()) == [0, 1, 2]

    # Expected timestamp-ordered (step, replicaid) for XTC frames per state:
    # state 0: (20000, r1), (40000, r0)
    # state 1: (20000, r0), (40000, r2)
    # state 2: (20000, r2), (40000, r1)
    expected_xtc_order = {
        0: [(20000, 1), (40000, 0)],
        1: [(20000, 0), (40000, 2)],
        2: [(20000, 2), (40000, 1)],
    }

    for sid in (0, 1, 2):
        assert summary[sid]["n_samples"] == 4
        assert summary[sid]["n_frames"] == 2

        df = pd.read_csv(summary[sid]["csv"])
        assert (df["stateid"] == sid).all()
        assert df["mdsteps"].tolist() == [10000, 20000, 30000, 40000]
        assert np.allclose(df["time"].to_numpy(), [40.0, 80.0, 120.0, 160.0])

        coords, boxes, times, steps = read_xtc(summary[sid]["xtc"].encode("utf-8"))
        assert len(steps) == 2
        assert steps.tolist() == [20000, 40000]
        assert np.allclose(times, [80.0, 160.0], atol=1e-4)

        for frame_idx, (exp_step, exp_rid) in enumerate(expected_xtc_order[sid]):
            exp_val = expected_coords[(sid, exp_step, exp_rid)]
            assert np.allclose(coords[:, :, frame_idx], exp_val, atol=2e-3)
            # Confirm matching CSV row has the exact same replicaid
            row = df.loc[df["mdsteps"] == exp_step]
            assert len(row) == 1
            assert int(row["replicaid"].iloc[0]) == exp_rid

    # Overwrite protection
    with pytest.raises(FileExistsError):
        sort_rundir_by_state(str(run_dir))

    # Overwrite via CLI must replace (not double-append) XTC frames
    rc = sort_main([str(run_dir), "--overwrite"])
    assert rc == 0
    for sid in (0, 1, 2):
        _, _, _, steps = read_xtc(str(run_dir / f"s{sid}" / "demo.xtc").encode("utf-8"))
        assert len(steps) == 2


def _test_sort_by_state_subset_and_skip_xtc(tmp_path):
    from atom_openmm.sort_by_state import sort_rundir_by_state

    run_dir = tmp_path / "sim"
    _make_synthetic_rundir(run_dir)
    out_dir = tmp_path / "out_subset"

    summary = sort_rundir_by_state(
        str(run_dir),
        outdir=str(out_dir),
        states=[0, 2],
        skip_xtc=True,
    )
    assert sorted(summary.keys()) == [0, 2]
    assert not (out_dir / "s1").exists()
    for sid in (0, 2):
        assert os.path.isfile(summary[sid]["csv"])
        assert summary[sid]["xtc"] is None
        assert summary[sid]["n_frames"] == 0
        assert not (out_dir / f"s{sid}" / "demo.xtc").exists()

