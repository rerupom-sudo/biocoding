#!/usr/bin/env python3
"""Append execution provenance to the generated assumptions report."""
from pathlib import Path
import json

root = Path(__file__).resolve().parent
report = root / "ASSUMPTIONS.md"
text = report.read_text()
heading = "\n## Launch and smoke-test provenance\n"
if heading not in text:
    text += heading + "\n" + (root / "execution_notes.md").read_text() + "\n"
    for directory in ("smoke_initial", "smoke_serial", "smoke"):
        path = root / directory / "run_manifest.json"
        if path.exists():
            manifest = json.loads(path.read_text())
            text += (f"- {directory}: validation {manifest.get('validation', {}).get('status', 'unknown')}; "
                     f"wall time {manifest.get('elapsed_seconds', float('nan')):.2f} seconds.\n")
    equivalence = root / "smoke_equivalence.json"
    if equivalence.exists():
        text += "\nSerial/parallel smoke comparison:\n\n```json\n" + equivalence.read_text().strip() + "\n```\n"
    report.write_text(text)
print("Appended execution provenance to ASSUMPTIONS.md")
