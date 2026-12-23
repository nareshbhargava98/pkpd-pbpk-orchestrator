"""Configuration loading helpers.

JSON is the canonical on-disk format so the project runs on NumPy, SciPy and
the standard library alone. YAML is accepted opportunistically when
:mod:`yaml` is importable.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

try:  # optional extra, see the "yaml" extra in pyproject.toml
    import yaml as _yaml
except ImportError:  # pragma: no cover - exercised only without PyYAML
    _yaml = None

YAML_AVAILABLE = _yaml is not None

__all__ = ["YAML_AVAILABLE", "load_config"]


def load_config(path: str | Path) -> dict[str, Any]:
    """Load a mapping from a JSON (always) or YAML (optional) file."""
    config_path = Path(path)
    if not config_path.is_file():
        raise FileNotFoundError(f"model definition not found: {config_path}")

    text = config_path.read_text(encoding="utf-8")
    if config_path.suffix.lower() in {".yaml", ".yml"}:
        if _yaml is None:
            raise RuntimeError(
                "PyYAML is not installed; convert the model definition to JSON "
                "or install the optional 'yaml' extra."
            )
        data = _yaml.safe_load(text)
    else:
        data = json.loads(text)

    if not isinstance(data, dict):
        raise ValueError(f"model definition root must be a mapping: {config_path}")
    return data
