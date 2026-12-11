"""Nonblocking source drift monitor. Does not claim numerical parity with a new SHA."""
import json
import os
from pathlib import Path
import sys
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
rows = []
for family, repo, fixture in (
    ("cdh", "Credible-Answers/did_multiplegt_dyn", "cdh"),
    ("didint", "ebjamieson97/DiDInt.jl", "didint_common"),
):
    pin = json.loads((ROOT / "tests/fixtures" / fixture / "PROVENANCE.json").read_text())["commit"]
    headers = {"Accept": "application/vnd.github+json", "User-Agent": "didsuite-upstream-monitor"}
    if os.getenv("GITHUB_TOKEN"):
        headers["Authorization"] = "Bearer " + os.environ["GITHUB_TOKEN"]
    request = urllib.request.Request(f"https://api.github.com/repos/{repo}/commits/main", headers=headers)
    try:
        with urllib.request.urlopen(request, timeout=30) as response:
            latest = json.load(response)["sha"]
        rows.append(dict(family=family, repository=repo, pinned=pin, latest=latest,
                         source_status="UNCHANGED" if latest == pin else "CHANGED",
                         numerical_status="NOT_RUN", reason="Fresh official execution required before extending the numerical evidence to this SHA"))
    except Exception as error:
        rows.append(dict(family=family, repository=repo, pinned=pin, latest=None,
                         source_status="FETCH_FAILED", numerical_status="NOT_RUN", reason=str(error)))
target = Path(sys.argv[1] if len(sys.argv) > 1 else "latest-upstream.json")
target.write_text(json.dumps(rows, indent=2) + "\n", encoding="utf-8")
print(json.dumps(rows, indent=2))
sys.exit(0 if all(row["source_status"] == "UNCHANGED" for row in rows) else 1)
