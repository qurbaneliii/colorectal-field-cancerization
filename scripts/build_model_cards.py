"""Write version 2.1.0 of the model cards.

The cards in `models/` belong to the published model run, and
reports/external_validation_report.json records their hashes, so they stay unchanged. Version
2.1.0 describes the same models with their current study role and intended use. Nothing about a
model changes: `model_version`, genes, threshold and hyperparameters come from the original card.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.run_compact_panel_analysis import MODEL_ROLES
from src.data.provenance import artifact_sha256

CARD_VERSION = "2.1.0"
FOLDER = "models/cards_v2.1.0"
SOURCES = {
    "task_b_model_card.json": ("task_b_field_effect", "models/task_b_final_model_card.json"),
    "task_c_exact_model_card.json": (
        "task_c_tumor_vs_adjacent", "models/task_c_primary_full_signature_model_card.json",
    ),
    "task_c_transport_model_card.json": (
        "task_c_tumor_vs_adjacent", "models/task_c_cross_platform_transport_model_card.json",
    ),
}


def build_card(root: Path, name: str) -> dict[str, object]:
    task, source = SOURCES[name]
    original = json.loads((root / source).read_text(encoding="utf-8"))
    # Sample lists and tuning tables stay in the original card.
    kept = {key: value for key, value in original.items() if len(json.dumps(value)) < 2000}
    return {
        "card_version": CARD_VERSION,
        "supersedes_text_of": {"path": source, "sha256": artifact_sha256(root / source)},
        "fields_only_in_original": sorted(original.keys() - kept.keys()),
        **kept,
        **MODEL_ROLES[task],
    }


def main() -> None:
    folder = ROOT / FOLDER
    folder.mkdir(parents=True, exist_ok=True)
    for name in SOURCES:
        text = json.dumps(build_card(ROOT, name), indent=2) + "\n"
        (folder / name).write_text(text, encoding="utf-8")


if __name__ == "__main__":
    main()
