"""Check the compiler runs for this event before sending Codecov notifications."""

from collections import Counter
from datetime import datetime
import json
import os
from pathlib import Path
import subprocess
import time


# Each compiler runs the same matrix on both OS releases. The induction
# interpolator matrix excludes vertex-centered BSSN.
MATRIX = {
    "ET-Legacy": 6, "c2p-routines": 4, "c2p-failure": 2, "tabulated-eos": 1,
    "piecewise-polytrope-eos": 1, "grhayl-core": 1, "flux": 2, "reconstruction": 2,
    "neutrinos": 3, "con-to-prim-tabulated": 1, "code-failure": 1,
    "induction-interpolators": 3, "induction-flux": 1,
}
PEERS = {"Ubuntu-clang", "Ubuntu-intel", "MacOS-gcc", "MacOS-clang"}


def api(path, field=None):
    command = ["gh", "api", f"/repos/{os.environ['GITHUB_REPOSITORY']}/{path}"]
    if field:
        pages = json.loads(subprocess.check_output(command + ["--paginate", "--slurp"]))
        return [item for page in pages for item in page[field]]
    return json.loads(subprocess.check_output(command))


def peers_required(event, payload):
    if event == "schedule":
        return True
    if event == "pull_request":
        pr = payload["pull_request"]
        base, head = pr["base"]["sha"], pr["head"]["sha"]
    else:
        base, head = payload["before"], payload["after"]
        if not base.strip("0") or payload.get("size", 0) > 1000:
            return True
    # GitHub evaluates path filters on up to 300 changed files. PRs use
    # the merge base. Pushes use a direct two-commit comparison.
    if event == "pull_request":
        changes = api(f"compare/{base}...{head}")["files"]
    else:
        changes = [{"filename": name} for name in subprocess.check_output(
            ["git", "diff", "--name-only", "-z", base, head], text=True).split("\0") if name][:300]
    for change in changes:
        path = change["filename"]
        if path in {".gitattributes", ".gitignore", "AUTHORS", "LICENSE"}:
            continue
        if path.startswith(("docs/", "wiki/", "implementations/")) or path.endswith((".md", ".markdown", ".rst")):
            continue
        return True
    return not changes


def check_jobs(run):
    name = run["name"]
    jobs = api(f"actions/runs/{run['id']}/jobs?filter=all&per_page=100", "jobs")
    latest = {}
    for job in jobs:
        if job["name"] == "Codecov final status" and name == "Ubuntu-gcc":
            continue
        previous = latest.get(job["name"])
        if previous is None or previous["run_attempt"] < job["run_attempt"]:
            latest[job["name"]] = job
    expected = Counter({key: 2 * count for key, count in MATRIX.items()})
    if name == "Ubuntu-gcc":
        expected["compose-regularized-eos"] = 1
    actual = Counter(job.split(" (")[0] for job in latest)
    if actual != expected:
        raise SystemExit(f"{name} has missing jobs {expected - actual} or unexpected jobs {actual - expected}")
    for title, job in latest.items():
        attempt = job["run_attempt"]
        if attempt > run["run_attempt"]:
            raise SystemExit(f"{name} started a newer attempt while checking {title}")
        if attempt < run["run_attempt"]:
            print(f"{name} reuses {title} from attempt {attempt} of run {run['id']}")
        upload = [step["conclusion"] for step in job["steps"] if step["name"] == "Generate coverage report"]
        required = name in {"Ubuntu-gcc", "Ubuntu-clang"} and title != "compose-regularized-eos"
        if job["conclusion"] != "success":
            raise SystemExit(f"{name} {title} ended with {job['conclusion']}, coverage step {upload}")
        if upload != (["success"] if required else []):
            raise SystemExit(f"{name} {title} has missing, skipped, failed or unexpected coverage step {upload}")


def tested_revision(run, number):
    # github.sha on pull_request is the tested merge commit. The runs API
    # exposes the source head separately and can omit the PR association.
    title = f"{run['name']} / {number or 0} / {os.environ['GITHUB_SHA']}"
    return run.get("display_title") == title


def same_event(peer, current, number):
    if not tested_revision(peer, number):
        return False
    if peer["event"] != current["event"] or peer["head_sha"] != current["head_sha"]:
        return False
    if peer["head_branch"] != current["head_branch"] or peer["head_repository"]["id"] != current["head_repository"]["id"]:
        return False
    if number and peer["pull_requests"] and number not in {pr["number"] for pr in peer["pull_requests"]}:
        return False
    # A schedule or PR event can recur on the same commit. Attempts retain
    # the original run creation time even when only failed jobs are rerun.
    created = datetime.fromisoformat(peer["created_at"])
    return abs((created - datetime.fromisoformat(current["created_at"])).total_seconds()) <= 300


def main():
    needs = json.loads(os.environ["LOCAL_NEEDS"])
    failed = {name: job["result"] for name, job in needs.items() if job["result"] != "success"}
    if failed or set(needs) != set(MATRIX) | {"compose-regularized-eos"}:
        raise SystemExit(f"Missing or unsuccessful Ubuntu GCC dependencies {failed}")
    event = os.environ["GITHUB_EVENT_NAME"]
    payload = json.loads(Path(os.environ["GITHUB_EVENT_PATH"]).read_text())
    current = api(f"actions/runs/{os.environ['GITHUB_RUN_ID']}")
    head = payload["pull_request"]["head"]["sha"] if event == "pull_request" else os.environ["GITHUB_SHA"]
    if (not tested_revision(current, payload.get("number"))
            or current["run_attempt"] != int(os.environ["GITHUB_RUN_ATTEMPT"]) or current["event"] != event
            or current["head_sha"] != head or current["name"] != "Ubuntu-gcc"):
        raise SystemExit("Ubuntu GCC run does not match the triggering revision or attempt")
    print(f"Checking {event} head {head}, checked out {os.environ['GITHUB_SHA']}", flush=True)
    check_jobs(current)
    if not peers_required(event, payload):
        print("Only implementation paths selected Ubuntu GCC. Peer workflows are intentionally filtered.")
        return
    for poll in range(300):
        runs = api(f"actions/runs?event={event}&head_sha={head}&per_page=100", "workflow_runs")
        peers = {}
        for run in runs:
            name = run["name"]
            if name not in PEERS or run["path"] != f".github/workflows/github-actions-{name}.yml":
                continue
            if not same_event(run, current, payload.get("number")):
                continue
            if name in peers:
                raise SystemExit(f"Ambiguous {name} runs for this event")
            peers[name] = run
        missing = PEERS - peers.keys()
        pending = {name for name, run in peers.items() if run["status"] != "completed"}
        for name in peers.keys() - pending:
            if peers[name]["conclusion"] != "success":
                raise SystemExit(f"{name} run {peers[name]['id']} ended with {peers[name]['conclusion']}")
        if not missing and not pending:
            for run in peers.values():
                check_jobs(run)
            return
        print(f"Missing {sorted(missing)}, still running {sorted(pending)}", flush=True)
        if poll < 299:
            time.sleep(30)
    raise SystemExit("Timed out waiting for required compiler workflows")


if __name__ == "__main__":
    main()
