from __future__ import annotations

import numpy as np
import pandas as pd

from src.modeling.evaluation import class_probability, classification_metrics


def locked_binary_predictions(
    model,
    x: np.ndarray,
    sample_ids: np.ndarray,
    patient_ids: np.ndarray,
    y_true: np.ndarray,
    representation: str,
    threshold: float = 0.5,
    external_negative_label: str = "normal_colon",
    external_positive_label: str = "primary_tumor",
) -> tuple[pd.DataFrame, dict[str, float]]:
    classes = np.asarray(model.named_steps["model"].classes_)
    if classes.size != 2 or set(classes) != {"adjacent_normal", "tumor"}:
        raise ValueError(f"Locked model has unexpected classes: {classes}")
    if not 0 <= threshold <= 1:
        raise ValueError("Locked threshold must lie in [0, 1]")
    fitted = model.predict_proba(x)
    normal_probability = class_probability(fitted, classes, "adjacent_normal")
    tumor_probability = class_probability(fitted, classes, "tumor")
    predicted = np.where(
        tumor_probability >= threshold, external_positive_label, external_negative_label
    )
    external_classes = np.asarray([external_negative_label, external_positive_label])
    probability = np.column_stack([normal_probability, tumor_probability])
    frame = pd.DataFrame(
        {
            "sample_id": sample_ids,
            "patient_id": patient_ids,
            "y_true": y_true,
            "y_pred": predicted,
            "representation": representation,
            "locked_threshold": threshold,
        }
    )
    frame[f"probability_{external_negative_label}"] = normal_probability
    frame[f"probability_{external_positive_label}"] = tumor_probability
    metrics = classification_metrics(
        y_true, predicted, probability, external_classes, include_calibration=True,
        positive_class=external_positive_label,
    )
    return frame, metrics
