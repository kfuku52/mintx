"""Read-only weekly release-build gate; ordinary push/PR checks remain unconditional."""
import json
import os
import re
import urllib.request


def release_input(name):
    return bool(re.match(r"^(src/|crates/|Cargo\.(toml|lock)$|scripts/ci_release_activity\.py$|bench/test_ci_release_activity\.py$|\.github/workflows/ci\.yml$)", name))


def requires_release(api, repository, sha, branch="main"):
    data = api(f"/repos/{repository}/actions/workflows/ci.yml/runs?branch={branch}&status=success&per_page=100")
    if not isinstance(data.get("workflow_runs"), list):
        raise ValueError("Malformed release build history")
    baseline = None
    for run in data["workflow_runs"]:
        if run.get("event") not in ("schedule", "workflow_dispatch"):
            continue
        if run.get("head_branch") != branch or not re.fullmatch(r"[a-f0-9]{40}", run.get("head_sha", "")):
            raise ValueError("Unexpected release build history")
        # One Rust job, and far fewer than 100 jobs per workflow, without pagination truncation.
        jobs = api(f"/repos/{repository}/actions/runs/{run['id']}/jobs?per_page=100")
        if not isinstance(jobs.get("jobs"), list) or jobs.get("total_count") != len(jobs["jobs"]):
            raise ValueError("Malformed release job history")
        if any(step.get("name") == "Build release binary" and step.get("conclusion") == "success"
               for job in jobs["jobs"] if job.get("conclusion") == "success"
               for step in job.get("steps", [])):
            baseline = run["head_sha"]
            break
    if baseline is None:
        return True
    if baseline == sha:
        return False
    diff = api(f"/repos/{repository}/compare/{baseline}...{sha}")
    if not isinstance(diff.get("files"), list) or diff.get("status") not in ("ahead", "identical", "behind", "diverged"):
        raise ValueError("Malformed release source comparison")
    if diff["status"] in ("behind", "diverged") or len(diff["files"]) >= 300:
        return True
    for file in diff["files"]:
        if not isinstance(file.get("filename"), str) or ("previous_filename" in file and not isinstance(file["previous_filename"], str)):
            raise ValueError("Malformed comparison path")
        if release_input(file["filename"]) or release_input(file.get("previous_filename", "")):
            return True
    return False


def main():
    def api(path):
        request = urllib.request.Request("https://api.github.com" + path, headers={
            "Authorization": "Bearer " + os.environ["GH_TOKEN"],
            "Accept": "application/vnd.github+json",
            "X-GitHub-Api-Version": "2022-11-28",
        })
        with urllib.request.urlopen(request, timeout=30) as response:
            return json.load(response)
    required = requires_release(api, os.environ["GITHUB_REPOSITORY"], os.environ["GITHUB_SHA"])
    with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as output:
        output.write("required=" + str(required).lower() + "\n")


if __name__ == "__main__":
    main()
