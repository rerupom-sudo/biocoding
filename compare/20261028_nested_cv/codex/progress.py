#!/usr/bin/env python3
"""Read-only, standard-library progress monitor for the full run."""
import json
from pathlib import Path
from datetime import datetime, timezone
from collections import Counter

root = Path(__file__).resolve().parent
status = json.loads((root / "status.json").read_text()) if (root / "status.json").exists() else {}
manifest = json.loads((root / "run_manifest.json").read_text()) if (root / "run_manifest.json").exists() else {}
fits = [json.loads(line) for line in (root / "fit_timings.jsonl").read_text().splitlines() if line]
warn = [json.loads(line) for line in (root / "warnings.jsonl").read_text().splitlines() if line] if (root / "warnings.jsonl").exists() else []
summary = {"time": datetime.now().astimezone().isoformat(timespec="seconds"),
           "status": status.get("status"), "completed_checkpoints": len(list((root / "checkpoints").glob("*.pkl"))),
           "total_checkpoints": 60, "completed_fits": len(fits), "total_fits": 2700,
           "phase": {key: status.get(key) for key in ("repeat", "fold", "representation")},
           "warnings": dict(Counter(r["category"] for r in warn))}
if manifest.get("started_utc"):
    summary["wall_hours"] = round((datetime.now(timezone.utc) - datetime.fromisoformat(manifest["started_utc"])).total_seconds() / 3600, 3)
if fits:
    summary["last_fit"] = fits[-1]["context"]
if (root / "full_run.exit").exists():
    summary["exit_code"] = int((root / "full_run.exit").read_text())
phase = summary["phase"]
print(f"{summary['time']} {summary['status']}: {summary['completed_fits']}/2700 fits, "
      f"{summary['completed_checkpoints']}/60 checkpoints, r{phase['repeat']} f{phase['fold']} "
      f"{phase['representation']}, {summary.get('wall_hours')} h, warnings={summary['warnings']}, "
      f"exit={summary.get('exit_code', 'pending')}")
print((root / "full_run.log").read_text().splitlines()[-1])
