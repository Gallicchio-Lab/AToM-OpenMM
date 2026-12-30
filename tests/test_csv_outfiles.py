import os
import shutil
import sys
import numpy as np
import pandas as pd
import pytest
import yaml

curr_dir = os.path.dirname(os.path.abspath(__file__))


def _test_convert_single_out_files(tmp_path):
    from atom_openmm.out_to_csv import (
        TRE_CSV_COLUMNS,
        ATM_CSV_COLUMNS,
        ATM_MULTISOFTPLUS_CSV_COLUMNS,
        convert_out_file_to_csv,
    )

    # 1. Legacy 11-column ATM .out
    atm_out = tmp_path / "atm.out"
    atm_out.write_text(
        "0 300.000000 1.000000 0.000000 0.000000 0.100000 110.000000 0.000000 -23467.643060 185.793380 0.000000\n"
        "1 300.000000 1.000000 0.000000 0.100000 0.100000 110.000000 0.000000 -23513.867934 170.602136 0.000000\n"
    )
    csv_path = convert_out_file_to_csv(
        str(atm_out), prnt_frequency=20000, time_step=0.004
    )
    df = pd.read_csv(csv_path)
    assert tuple(df.columns) == ATM_CSV_COLUMNS
    assert df["mdsteps"].tolist() == [20000, 40000]
    assert np.allclose(df["time"].to_numpy(), [80.0, 160.0])
    assert df["stateid"].tolist() == [0, 1]
    assert df["direction"].tolist() == [1, 1]

    # Overwrite protection
    with pytest.raises(FileExistsError):
        convert_out_file_to_csv(str(atm_out), prnt_frequency=20000, time_step=0.004)
    convert_out_file_to_csv(
        str(atm_out), prnt_frequency=10000, time_step=0.002, overwrite=True
    )
    df2 = pd.read_csv(csv_path)
    assert df2["mdsteps"].tolist() == [10000, 20000]
    assert np.allclose(df2["time"].to_numpy(), [20.0, 40.0])

    # 2. Legacy 13-column multisoftplus ATM .out (without timing info)
    msp_out = tmp_path / "msp.out"
    msp_out.write_text(
        "2 300.0 1.0 0.0 0.2 0.5 0.1 100.0 120.0 0.0 -1000.0 50.0 10.0\n"
    )
    msp_csv = convert_out_file_to_csv(str(msp_out))
    df_msp = pd.read_csv(msp_csv)
    assert tuple(df_msp.columns) == ATM_MULTISOFTPLUS_CSV_COLUMNS
    assert df_msp["mdsteps"].tolist() == [1]
    assert np.isnan(df_msp["time"].iloc[0])
    assert df_msp["lambda3"].iloc[0] == pytest.approx(0.5)
    assert df_msp["u1"].iloc[0] == pytest.approx(120.0)

    # 3. Legacy 3-column TRE .out
    tre_out = tmp_path / "tre.out"
    tre_out.write_text("0 300.0 -50000.0\n1 310.0 -49500.0\n")
    tre_csv = convert_out_file_to_csv(str(tre_out), prnt_frequency=5000, time_step=0.002)
    df_tre = pd.read_csv(tre_csv)
    assert tuple(df_tre.columns) == TRE_CSV_COLUMNS
    assert df_tre["mdsteps"].tolist() == [5000, 10000]
    assert np.allclose(df_tre["time"].to_numpy(), [10.0, 20.0])
    assert df_tre["stateid"].tolist() == [0, 1]


def _test_convert_rundir_and_uwham_csv(tmp_path):
    from atom_openmm.out_to_csv import ATM_CSV_COLUMNS, convert_rundir_out_to_csv
    from atom_openmm.uwham import calculate_uwham_from_rundir, main as uwham_main

    src_dir = os.path.join(curr_dir, "TYK2_A02_A09", "TYK2_A02_A09_r0_1")
    run_dir = tmp_path / "TYK2_csv"
    shutil.copytree(src_dir, run_dir)

    # Unconverted legacy .out-only directory should error with guidance to run atm_out_to_csv
    with pytest.raises(FileNotFoundError, match="atm_out_to_csv"):
        calculate_uwham_from_rundir(str(run_dir), "QB_A02_A09", mintimeid=70)

    # Convert .out -> .csv and remove .out files
    written = convert_rundir_out_to_csv(
        str(run_dir),
        prnt_frequency=20000,
        time_step=0.002,
        remove_out=True,
    )
    assert len(written) == 22
    for csv_path in written:
        assert os.path.isfile(csv_path)
        assert not os.path.exists(os.path.splitext(csv_path)[0] + ".out")

    df0 = pd.read_csv(run_dir / "r0" / "QB_A02_A09.csv")
    assert tuple(df0.columns) == ATM_CSV_COLUMNS
    assert df0["mdsteps"].iloc[0] == 20000
    assert df0["time"].iloc[0] == pytest.approx(40.0)

    # UWHAM on converted .csv files matches expected free energies
    csv_ddg, csv_std, csv_data = calculate_uwham_from_rundir(
        str(run_dir), "QB_A02_A09", mintimeid=70
    )
    assert csv_data["nsamples"] == 351
    assert csv_ddg == pytest.approx(-1.062, abs=2e-3)
    assert csv_std == pytest.approx(0.199, abs=2e-3)
    assert csv_data["dg_leg1"] == pytest.approx(15.155, abs=2e-3)
    assert csv_data["dg_leg2"] == pytest.approx(16.2175, abs=2e-3)
    assert "mdsteps" in csv_data["df_leg1"].columns
    assert "time" in csv_data["df_leg1"].columns

    # Test uwham CLI on CSV-only directory with auto-detected jobname and default QC plot
    leg1_out = tmp_path / "leg1.csv"
    leg2_out = tmp_path / "leg2.csv"
    default_qc = run_dir / "QB_A02_A09_qc.png"
    old_argv = sys.argv
    try:
        sys.argv = [
            "uwham",
            "--rundir",
            str(run_dir),
            "--leg1DataCSVoutFile",
            str(leg1_out),
            "--leg2DataCSVoutFile",
            str(leg2_out),
        ]
        uwham_main()
        assert default_qc.is_file() and default_qc.stat().st_size > 0

        # --no-qc-plot suppresses plot creation
        default_qc.unlink()
        sys.argv = [
            "uwham",
            "--rundir",
            str(run_dir),
            "--no-qc-plot",
        ]
        uwham_main()
        assert not default_qc.exists()

        # Explicit --plotOutFile writes to custom location
        custom_qc = tmp_path / "custom_qc.png"
        sys.argv = [
            "uwham",
            "--rundir",
            str(run_dir),
            "--plotOutFile",
            str(custom_qc),
        ]
        uwham_main()
        assert custom_qc.is_file() and custom_qc.stat().st_size > 0
        assert not default_qc.exists()
    finally:
        sys.argv = old_argv

    df_leg1 = pd.read_csv(leg1_out)
    df_leg2 = pd.read_csv(leg2_out)
    assert "W" in df_leg1.columns and "W" in df_leg2.columns
    assert "mdsteps" in df_leg1.columns and "time" in df_leg1.columns
    assert df_leg1["W"].sum() == pytest.approx(1.0, rel=1e-3)
    assert df_leg2["W"].sum() == pytest.approx(1.0, rel=1e-3)


def _test_cli_atm_out_to_csv_with_config(tmp_path):
    from atom_openmm.out_to_csv import main as convert_main

    run_dir = tmp_path / "sim"
    (run_dir / "r0").mkdir(parents=True)
    (run_dir / "r1").mkdir(parents=True)

    cfg = {
        "BASENAME": "demo",
        "PRNT_FREQUENCY": 20000,
        "TIME_STEP": 0.004,
    }
    with open(run_dir / "demo.yaml", "w") as handle:
        yaml.safe_dump(cfg, handle)

    sample_line = (
        "0 300.0 1.0 0.0 0.0 0.1 110.0 0.0 -1000.0 50.0 0.0\n"
        "1 300.0 1.0 0.0 0.1 0.1 110.0 0.0 -1005.0 45.0 1.0\n"
    )
    (run_dir / "r0" / "demo.out").write_text(sample_line)
    (run_dir / "r1" / "demo.out").write_text(sample_line)

    rc = convert_main([str(run_dir)])
    assert rc == 0

    for idx in (0, 1):
        df = pd.read_csv(run_dir / f"r{idx}" / "demo.csv")
        assert df["mdsteps"].tolist() == [20000, 40000]
        assert np.allclose(df["time"].to_numpy(), [80.0, 160.0])
        assert df["stateid"].tolist() == [0, 1]

