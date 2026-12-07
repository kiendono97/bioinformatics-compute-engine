import os
from pathlib import Path

summary = ["## Public omics compute", "", "Synthetic checks are software verification, not biological validation.", ""]
p = Path("test-output/r-smoke.tsv")
if p.exists():
    summary += ["### R smoke tests", "", "```text", p.read_text().strip(), "```", ""]
success = Path("test-output/R_SUCCESS.txt")
summary += ["R suite: " + (success.read_text().strip() if success.exists() else "No completed R smoke suite recorded"),
            "", "Consult job steps for Python test and overall run status. No secrets or private repositories are needed."]
text = "\n".join(summary)+"\n"
Path("results").mkdir(exist_ok=True)
Path("results/summary.md").write_text(text)
if os.environ.get("GITHUB_STEP_SUMMARY"):
    with open(os.environ["GITHUB_STEP_SUMMARY"], "a") as stream: stream.write(text)
print(text)
