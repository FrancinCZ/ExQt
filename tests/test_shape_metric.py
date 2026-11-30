# Settings → Shape metric (feedback 2026-11-30): in MED1/POL II ExM and in confocal data almost every main
# axis points along Z, so 3D FA measures the PSF/Z-step artifact. With "xy" the FA panels, per-nucleus tables
# and Globular/Elongated classes use FA_xy; the batch CSV keeps both values, so old runs can be switched.
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from shape_metric import apply_shape_metric, fa_axis_label, normalize_shape_metric, shape_metric_of


def _objects():
    return pd.DataFrame({
        "A_object": [0.95, 0.95, 0.30, 0.90],
        "FA_xy": [0.20, 0.80, 0.70, np.nan],
        "condensate_class": [
            "Elongated (High FA) / Profile-Unavailable",
            "Elongated (High FA) / Core-Enriched",
            "Globular (Low FA) / No Significant Gradient",
            "Unclassified (QC)",
        ],
    })


def test_xy_switches_fa_and_shape_class_and_keeps_3d_values():
    switched = apply_shape_metric(_objects(), "xy")
    assert switched["A_object"].tolist()[:3] == [0.20, 0.80, 0.70]
    assert switched["A_object_3d"].tolist() == [0.95, 0.95, 0.30, 0.90]
    assert switched["condensate_class"].tolist() == [
        "Globular (Low FA) / Profile-Unavailable",
        "Elongated (High FA) / Core-Enriched",
        "Elongated (High FA) / No Significant Gradient",
        "Unclassified (QC)",
    ]
    assert switched["condensate_class_3d"].iloc[0].startswith("Elongated")
    assert shape_metric_of(switched) == "xy" and fa_axis_label(switched).startswith("FA_xy")


def test_switching_twice_or_back_never_loses_the_3d_values():
    twice = apply_shape_metric(apply_shape_metric(_objects(), "xy"), "xy")
    assert twice["A_object_3d"].tolist() == [0.95, 0.95, 0.30, 0.90]
    back = apply_shape_metric(twice, "3d")
    pd.testing.assert_series_equal(back["A_object"], _objects()["A_object"])
    assert back["condensate_class"].tolist() == _objects()["condensate_class"].tolist()
    assert shape_metric_of(back) == "3d" and "A_object_3d" not in back.columns


def test_default_is_3d_and_old_runs_without_fa_xy_fail_clearly():
    assert normalize_shape_metric(None) == "3d" and normalize_shape_metric("FA_xy") == "xy"
    assert apply_shape_metric(_objects(), "3d")["A_object"].tolist() == _objects()["A_object"].tolist()
    with pytest.raises(ValueError, match="FA_xy"):
        apply_shape_metric(_objects().drop(columns="FA_xy"), "xy")


def test_per_nucleus_summary_names_the_metric():
    from nucleus_stats import ALL_NUCLEI, per_nucleus_table, summary_tables

    objects = _objects().iloc[:3].assign(filename="img.tif", cell_id=1, primary_qc_valid=True,
                                          partition_coefficient=2.0, volume_bio_um3=0.1)
    table, _ = summary_tables(per_nucleus_table(apply_shape_metric(objects, "xy")))
    assert table.loc["Mean FA_xy (object, XY only)", ALL_NUCLEI] == "0.57"
    assert table.loc["Total Globular (Low FA)", ALL_NUCLEI] == "33.3%"
    table, _ = summary_tables(per_nucleus_table(objects))
    assert "Mean FA (object)" in table.index and table.loc["Total Globular (Low FA)", ALL_NUCLEI] == "33.3%"


def test_standard_figure_and_pdf_table_say_which_fa():
    from partitioning_plots import _summary_table_rows
    from postprocessing import build_standard_figure

    objects = _objects().iloc[:3].assign(
        filename="img.tif", cell_id=1, object_id=[1, 2, 3], volume_bio_um3=0.1, partition_coefficient=2.0,
        K_valid=True, mode="3d", is_3d=True, volume_px=600, touches_image_edge=False, touches_roi_edge=False,
        main_axis_angle_to_z_deg=[5.0, 10.0, 80.0])
    fig = build_standard_figure(apply_shape_metric(objects, "xy"), 0.01, 1.0)
    assert any(ax.get_ylabel().startswith("FA_xy") for ax in fig.axes)
    plt.close(fig)
    rows = dict(_summary_table_rows(objects, "s"))
    assert "consider FA_xy" in rows["Main axis within 30° of Z"] and rows["Shape metric (FA, classes)"] == "FA 3D"
    rows = dict(_summary_table_rows(apply_shape_metric(objects, "xy"), "s"))
    assert "consider" not in rows["Main axis within 30° of Z"] and rows["Shape metric (FA, classes)"] == "FA_xy (XY only)"


def _write_run(folder, fa_3d, fa_xy):
    folder.mkdir(parents=True)
    rows = [dict(filename="img.tif", cell_id=1, object_id=i + 1, volume_bio_um3=0.05, partition_coefficient=3.0,
                 K_valid=True, A_object=fa_3d, FA_xy=fa_xy, condensate_class="Elongated (High FA) / Profile-Unavailable",
                 mode="3d", is_3d=True, volume_px=600, touches_image_edge=False, touches_roi_edge=False)
            for i in range(4)]
    pd.DataFrame(rows).to_csv(folder / "run_Output_Batch_3d.csv", index=False)
    metadata = {"parameters": {"plot_min_size": 0.01, "plot_max_size": 1.0, "mode": "3d",
                               "expansion_factor": 8.0, "min_voxels": 50}}
    (folder / "run_Output_Batch_3d_metadata.json").write_text(json.dumps(metadata), encoding="utf-8")


def test_merge_and_compare_apply_the_metric_to_existing_runs(tmp_path):
    from postprocessing import compare_run_groups, merge_statistics_folder

    _write_run(tmp_path / "MED1" / "r1", 0.95, 0.2)
    _write_run(tmp_path / "SON" / "r1", 0.95, 0.9)
    groups = [("MED1", tmp_path / "MED1"), ("SON", tmp_path / "SON")]
    result = compare_run_groups(groups, tmp_path / "cmp" / "C.png", shape_metric="xy")
    assert result["shape_metric"] == "xy"
    summary = pd.read_excel(result["excel"], sheet_name="Summary_Per_Nucleus").set_index("Metric")
    assert summary.loc["Mean FA_xy (object, XY only)", "MED1"] == "0.20"
    assert summary.loc["Total Globular (Low FA)", "MED1"] == "100.0%"
    assert summary.loc["Total Elongated (High FA)", "SON"] == "100.0%"
    result = compare_run_groups(groups, tmp_path / "cmp" / "C3d.png")
    summary = pd.read_excel(result["excel"], sheet_name="Summary_Per_Nucleus").set_index("Metric")
    assert summary.loc["Total Elongated (High FA)", "MED1"] == "100.0%"
    # The batch CSV itself is never changed.
    assert pd.read_csv(tmp_path / "MED1" / "r1" / "run_Output_Batch_3d.csv")["A_object"].eq(0.95).all()

    merged = merge_statistics_folder(tmp_path, tmp_path / "Merged.xlsx", shape_metric="xy")
    sheets = pd.read_excel(merged["excel"], sheet_name=None)
    summary = sheets["Summary_Per_Nucleus"].set_index("Metric")
    assert merged["shape_metric"] == "xy" and summary.loc["Mean FA_xy (object, XY only)", "SON"] == "0.90"


def test_settings_dialog_stores_shape_metric(tmp_path):
    import os
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtCore import QSettings
    from PySide6.QtWidgets import QApplication
    from App import AdvancedSettingsDialog, _shape_metric_setting

    app = QApplication.instance() or QApplication([])
    settings = QSettings(str(tmp_path / "s.ini"), QSettings.IniFormat)
    dialog = AdvancedSettingsDialog()
    dialog.settings = settings
    dialog.load_adv_settings()
    assert dialog.shape_metric_combo.currentData() == "3d"
    dialog.shape_metric_combo.setCurrentIndex(dialog.shape_metric_combo.findData("xy"))
    dialog.accept()
    assert _shape_metric_setting(settings) == "xy"
