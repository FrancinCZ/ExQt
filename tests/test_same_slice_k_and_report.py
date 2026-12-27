# Review 2026-12-22: additional K from the nucleoplasm of the object's own Z slices, radial-profile
# fractions counted only among objects with a profile, alignment REVIEW kept out of the radial page,
# and a warning for ROI shapes too small to be a nucleus.
from unittest.mock import patch

import numpy as np
import pandas as pd
import pytest
import tifffile
from openpyxl import load_workbook

import postprocessing
from Batch import process_condensates
from postprocessing import _prepare_reporting_frames, _radial_profile_fractions, generate_rezim_a_plots
from roi_tools import small_roi_warnings

SHAPE = (6, 40, 40)


def _image():
    """Nucleoplasm 10, 100, 200, 100, 10, 10; every object is 5x its local nucleoplasm."""
    levels = np.array([10, 100, 200, 100, 10, 10], dtype=float)
    raw = np.broadcast_to(levels[:, None, None], SHAPE).copy()
    mask = np.zeros(SHAPE, dtype=np.uint8)
    for box in ((slice(0, 1), slice(4, 8), slice(4, 8)), (slice(1, 4), slice(18, 24), slice(18, 24)),
                (slice(4, 5), slice(30, 34), slice(30, 34))):
        mask[box] = 1
    raw[mask > 0] *= 5
    return raw.astype(np.uint16), mask


def _run(tmp_path, raw, mask, **kwargs):
    tifffile.imwrite(tmp_path / "img.tif", raw)
    tifffile.imwrite(tmp_path / "img_Mask.tif", mask)

    def roi(shape, is_3d):
        labels = np.zeros(shape, dtype=np.uint8)
        labels[..., 1:39, 1:39] = 1
        return labels

    options = dict(mode="3d", min_voxels=1, pixel_size_nm=100.0, z_step_nm=100.0, signal_channel=0, dapi_channel=0)
    options.update(kwargs)
    return process_condensates(
        tif_path=tmp_path / "img.tif", mask_path=tmp_path / "img_Mask.tif", auto_roi=False,
        request_roi_func=roi, roi_output_dir=tmp_path, **options)


def test_same_slice_k_ignores_dim_slices(tmp_path):
    df = pd.DataFrame(_run(tmp_path, *_image())).sort_values("Z_px")
    middle = df.iloc[1]
    #Standard K: nucleoplasm of slices 0-4, including the dim ends.
    assert middle["nucleoplasm_mean_intensity"] == pytest.approx(84, abs=1)
    assert middle["partition_coefficient"] > 7
    assert middle["nucleoplasm_same_z_mean_intensity"] == pytest.approx(400 / 3, abs=0.01)
    assert df["partition_coefficient_same_z"].tolist() == [5.0, 5.0, 5.0]


def test_same_slice_k_subtracts_offset(tmp_path):
    raw, mask = _image()
    df = pd.DataFrame(_run(tmp_path, raw + 50, mask, detector_offset_adu=50.0))
    assert df["partition_coefficient_same_z"].tolist() == [5.0, 5.0, 5.0]


def test_same_slice_k_equals_standard_k_in_2d(tmp_path):
    raw, mask = _image()
    df = pd.DataFrame(_run(tmp_path, raw, mask, mode="2d"))
    assert (df["partition_coefficient_same_z"] == df["partition_coefficient"]).all()


def test_same_slice_k_missing_when_standard_k_has_no_nucleus(tmp_path):
    raw, mask = _image()
    tifffile.imwrite(tmp_path / "img.tif", raw)
    tifffile.imwrite(tmp_path / "img_Mask.tif", mask)
    df = pd.DataFrame(process_condensates(
        tif_path=tmp_path / "img.tif", mask_path=tmp_path / "img_Mask.tif", mode="3d", min_voxels=1, auto_roi=True,
        pixel_size_nm=100.0, z_step_nm=100.0, signal_channel=0, dapi_channel=0, roi_output_dir=tmp_path))
    assert df["partition_coefficient_same_z"].isna().all()


def _objects(n_profile=4, n_small=6):
    """n_profile objects with a rising profile (one falling), n_small kept without a profile."""
    n = n_profile + n_small
    has = np.arange(n) < n_profile
    df = pd.DataFrame({
        "filename": "img.tif", "cell_id": 1, "object_id": range(1, n + 1), "is_3d": True,
        "volume_bio_um3": 0.1, "partition_coefficient": 4.0, "partition_coefficient_same_z": 3.0,
        "nucleoplasm_mean_intensity": 100.0, "nucleoplasm_same_z_mean_intensity": 130.0, "K_valid": True,
        "A_object": 0.4, "A_shell": np.where(has, 0.2, np.nan), "A_middle": np.where(has, 0.3, np.nan),
        "A_core": np.where(has, 0.5, np.nan), "Delta_A_core_shell": np.where(has, 0.3, np.nan),
        "A_object_valid": True, "A_shell_valid": has, "A_middle_valid": has, "A_core_valid": has,
        "radial_profile_valid": has, "small_objects_kept": True, "mode_a_primary_include": True,
        "mode_a_qc_reason": "", "condensate_class": "Globular", "alignment_status": "not_aligned",
    })
    df.loc[0, ["A_shell", "A_core", "Delta_A_core_shell"]] = [0.5, 0.2, -0.3]
    return df


def test_fractions_use_only_objects_with_a_profile():
    primary = _prepare_reporting_frames(_objects(), 0.01, 1.0)[1]
    assert len(primary) == 10
    assert _radial_profile_fractions(primary) == (0.75, 0.75)
    no_profile = _prepare_reporting_frames(_objects(0, 3), 0.01, 1.0)[1]
    assert np.isnan(_radial_profile_fractions(no_profile.assign(Delta_A_core_shell=np.nan))).all()


def test_excel_summary_formulas_and_new_columns(tmp_path):
    path = tmp_path / "img_Output_Batch_3d.csv"
    _objects().to_csv(path, index=False)
    result = postprocessing.generate_excel_stats(path, 0.01, 1.0)
    book = load_workbook(result["excel"])
    cells = {row[4].value: row[5].value for row in book["Summary"].iter_rows(min_row=5, max_row=12)}
    assert ",TRUE)/COUNT(" in cells["Monotonic shell ≤ middle ≤ core"]
    assert ',">0")/COUNT(' in cells["Fraction with Delta A > 0"]
    header = [cell.value for cell in book["Primary_Objects"][1]]
    assert "partition_coefficient_same_z" in header and "nucleoplasm_same_z_mean_intensity" in header


@pytest.mark.parametrize("status, expected", [("REVIEW", 0), ("REVIEW_OUTSIDE_ROI", 4), ("not_aligned", 4)])
def test_radial_page_excludes_alignment_review(tmp_path, status, expected):
    path = tmp_path / "img_Output_Batch_3d.csv"
    _objects().assign(alignment_status=status).to_csv(path, index=False)
    heights = []
    original = postprocessing.plt.Axes.bar

    def bar(self, x, height, *args, **kwargs):
        heights.append(list(height))
        return original(self, x, height, *args, **kwargs)

    with patch.object(postprocessing.plt.Axes, "bar", bar):
        assert generate_rezim_a_plots(path, 0.01, 1.0) is not None
    assert heights[-1][-1] == expected


def test_small_roi_warning_only_for_stray_shapes():
    cells = np.zeros((3, 400, 400), dtype=np.int32)
    cells[:, 10:110, 10:110] = 1
    cells[:, 200:260, 200:260] = 2
    assert small_roi_warnings(cells) == []
    cells[:, 300, 300] = 3
    warnings = small_roi_warnings(cells)
    assert len(warnings) == 1 and "Nucleus 3" in warnings[0] and "1 px" in warnings[0]
    assert small_roi_warnings(np.zeros((20, 20), dtype=np.int32)) == []


def test_small_roi_asks_before_it_is_used(tmp_path):
    from PySide6.QtWidgets import QApplication, QMessageBox
    from App import ExQt

    app = QApplication.instance() or QApplication([])
    assert app is not None
    cells = np.zeros((400, 400), dtype=np.int32)
    cells[5, 5] = 1
    with patch.object(QMessageBox, "question", return_value=QMessageBox.No) as question:
        assert ExQt._small_roi_accepted(None, cells) is False
        assert question.called
    with patch.object(QMessageBox, "question", return_value=QMessageBox.Yes):
        assert ExQt._small_roi_accepted(None, cells) is True
    cells[50:150, 50:150] = 2
    cells[5, 5] = 0
    with patch.object(QMessageBox, "question") as question:
        assert ExQt._small_roi_accepted(None, cells) is True
        assert not question.called
