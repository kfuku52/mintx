import importlib.util
from pathlib import Path
import unittest

spec = importlib.util.spec_from_file_location("ci_release_activity", Path(__file__).resolve().parents[1] / "scripts/ci_release_activity.py")
activity = importlib.util.module_from_spec(spec)
spec.loader.exec_module(activity)
BASE, HEAD = "a" * 40, "b" * 40
RUN = {"id": 1, "event": "schedule", "head_branch": "main", "head_sha": BASE}
JOB = {"conclusion": "success", "steps": [{"name": "Build release binary", "conclusion": "success"}]}


def api(runs=None, jobs=None, files=None, status="ahead"):
    def read(path):
        if "/compare/" in path:
            return {"files": files or [], "status": status}
        if "/jobs?" in path:
            result = [JOB] if jobs is None else jobs
            return {"total_count": len(result), "jobs": result}
        return {"workflow_runs": [RUN] if runs is None else runs}
    return read


class ReleaseActivityTest(unittest.TestCase):
    def test_skip_exact_sha_and_unrelated_changes(self):
        self.assertFalse(activity.requires_release(api(), "fixture/repo", BASE))
        self.assertFalse(activity.requires_release(api(files=[{"filename": "README.md"}]), "fixture/repo", HEAD))

    def test_unqualified_and_skipped_runs_do_not_advance_baseline(self):
        for read in [api(runs=[]), api(runs=[{**RUN, "event": "push"}]), api(jobs=[]),
                     api(jobs=[{**JOB, "steps": [{"name": "Build release binary", "conclusion": "skipped"}]}])]:
            self.assertTrue(activity.requires_release(read, "fixture/repo", HEAD))

    def test_source_dependency_deleted_or_renamed_changes_and_truncation_run(self):
        for file in [{"filename": "src/main.rs"}, {"filename": "Cargo.lock"},
                     {"filename": "crates/mintx-io/Cargo.toml", "status": "removed"},
                     {"filename": "archive.txt", "previous_filename": "src/main.rs"}]:
            self.assertTrue(activity.requires_release(api(files=[file]), "fixture/repo", HEAD))
        self.assertTrue(activity.requires_release(api(status="diverged"), "fixture/repo", HEAD))
        self.assertTrue(activity.requires_release(api(files=[{"filename": "README.md"}] * 300), "fixture/repo", HEAD))

    def test_api_and_malformed_data_fail_visibly(self):
        def fail(_):
            raise OSError("unavailable")
        with self.assertRaises(OSError):
            activity.requires_release(fail, "fixture/repo", HEAD)
        with self.assertRaises(ValueError):
            activity.requires_release(lambda _: {}, "fixture/repo", HEAD)
        with self.assertRaises(ValueError):
            activity.requires_release(api(files=[{}]), "fixture/repo", HEAD)
