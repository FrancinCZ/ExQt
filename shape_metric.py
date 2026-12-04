"""Which FA the reports use for object shape: 3D FA (A_object) or FA in the XY plane only (FA_xy).

Feedback 2026-11-30: in confocal/IF and in some ExM data (MED1, POL II) almost every main axis points
along Z (PSF, coarse Z step), so 3D FA measures that artifact. With "xy" the reports use FA_xy for the
FA panels, the per-nucleus tables and the Globular/Elongated split. The batch CSV is never changed:
the switch is applied to a copy when reports, Merge or Compare read it, so old runs can be switched
without re-running them. The radial layer FA (shell/middle/core) stays 3D.
"""
import numpy as np
import pandas as pd

from reference_values import reference_value

SHAPE_METRICS = ("3d", "xy")
SHAPE_METRIC_NAMES = {"3d": "FA 3D", "xy": "FA_xy (XY only)"}
FA_AXIS_LABELS = {"3d": "FA (object)", "xy": "FA_xy (object, XY only)"}
SHAPE_PREFIXES = ("Globular (Low FA)", "Elongated (High FA)")
CLASS_COLUMNS = ("condensate_class", "particle_class")


def normalize_shape_metric(value):
    text = str(value or "3d").strip().lower()
    return "xy" if text in ("xy", "fa_xy", "fa xy") else "3d"


def shape_metric_of(frame):
    """Metric a frame was prepared with ("3d" when it was never switched)."""
    if frame is None or "fa_metric" not in getattr(frame, "columns", ()):
        return "3d"
    values = frame["fa_metric"].dropna().astype(str)
    return "xy" if len(values) and values.iloc[0] == "FA_xy" else "3d"


def fa_axis_label(frame):
    return FA_AXIS_LABELS[shape_metric_of(frame)]


def _shape_class(name, fa, boundary):
    name = str(name)
    prefix = next((p for p in SHAPE_PREFIXES if name.startswith(p)), None)
    if prefix is None:
        return name
    if not np.isfinite(fa):
        return "Unclassified"
    shape = SHAPE_PREFIXES[0] if fa < boundary else SHAPE_PREFIXES[1]
    return shape + name[len(prefix):]


def apply_shape_metric(df, metric):
    """Copy of df whose A_object and shape classes follow the chosen metric.

    With "xy": A_object = FA_xy (3D value kept in A_object_3d) and the Globular/Elongated part of the
    class is decided from FA_xy with the same boundary (3D class kept in <class column>_3d). Rows
    without a shape class (QC-excluded, Punctate) keep their class. Column fa_metric names the metric.
    """
    metric = normalize_shape_metric(metric)
    out = df.copy()
    #A frame switched before is first restored, so applying twice never loses the 3D values.
    if "A_object_3d" in out.columns:
        out["A_object"] = out.pop("A_object_3d")
        for column in CLASS_COLUMNS:
            if f"{column}_3d" in out.columns:
                out[column] = out.pop(f"{column}_3d")
    if metric == "3d" or "A_object" not in out.columns:
        out["fa_metric"] = "FA_3D"
        return out
    if "FA_xy" not in out.columns:
        raise ValueError(
            "FA_xy is not in this run's CSV (run made before FA_xy existed). Re-run it, or set "
            "Settings → Shape metric to FA 3D."
        )
    fa_xy = pd.to_numeric(out["FA_xy"], errors="coerce")
    out["A_object_3d"] = out["A_object"]
    out["A_object"] = fa_xy
    boundary = reference_value("fa_globular_boundary")
    for column in CLASS_COLUMNS:
        if column in out.columns:
            out[f"{column}_3d"] = out[column]
            out[column] = [_shape_class(name, fa, boundary) for name, fa in zip(out[column], fa_xy)]
    out["fa_metric"] = "FA_xy"
    return out

