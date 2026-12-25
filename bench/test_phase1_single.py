"""Offline continuation tests. Only the scheduler, transport and mount are simulated."""
import contextlib
import io
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import phase1 as base
from phase1_fixture import use_frozen_project
import phase1_plan as plan
import phase1_single as single
import phase1_single_hgc as hgc
import phase1_store as store


class Continuation(unittest.TestCase):
    def setUp(self):
        use_frozen_project(self)
        tmp = self.enterContext(tempfile.TemporaryDirectory())
        self.work = Path(tmp).resolve()
        self.root = self.work/hgc.RUN
        self.archive = self.work/"archive"
        self.archive.mkdir()
        self.frozen = plan.audit()
        self.batches = list(plan.jobs(self.frozen))
        self.rows = {r["run"]: r for r in self.frozen["samples"]}
        self.relay = base.Relay(base.STORAGE, hgc.RUN, base.bundle(self.frozen))
        self.remote = single.scheduler(self.relay)
        self.enterContext(patch.object(store, "WORK", self.work))
        self.enterContext(patch.object(store, "ARCHIVE", self.archive))
        self.enterContext(patch.object(store, "mount", return_value="mount"))
        self.active = self.enterContext(patch.object(hgc, "scheduler", return_value=[]))
        self.qsub = self.enterContext(patch.object(subprocess, "check_output", side_effect=self.node))
        self.enterContext(patch.object(single, "guard"))
        self.enterContext(patch.object(self.relay, "call", side_effect=self.call))
        self.enterContext(patch.object(self.remote, "call", side_effect=self.schedule))
        self.send = self.enterContext(patch.object(self.relay, "transfer", side_effect=self.transfer))
        self.enterContext(patch.object(single, "time")).sleep.side_effect = AssertionError("unexpected wait")
        self.enterContext(patch.object(hgc, "PACKAGE", self.relay.lock))
        self.enterContext(patch.object(hgc, "BINARY", plan.digest(b"binary")))
        self.enterContext(patch.object(hgc, "CPU", plan.digest(b"xeon")))
        self.log = self.enterContext(contextlib.redirect_stdout(io.StringIO()))
        self.relay.install(self.batches)
        store.create(self.root/"mintx", b"binary")
        self.enterContext(patch.object(hgc, "OWNER", store.sha(self.root/"owner")))
        prefix, prior, inputs = {}, [], {}
        for i, batch in enumerate(self.batches[:hgc.CUTOFF]):
            stage = self.root/batch
            stage.mkdir()
            store.create(stage/"node.sh", self.relay.script)
            job = prefix[batch] = str(1000+i)
            store.create(stage/"id", job.encode())
            for unit in base.units(batch):
                report = self.stage(stage, unit, job)
                if batch.startswith("qc-"):
                    inputs[report["run"]] = base.fingerprint(report)
                state = self.relay.call("hgc", "poll", unit)
                item = self.relay.archive(unit, state)
                if i < hgc.CUTOFF-1:
                    prior.append(item["receipt"])
            store.create(stage/"exit", b"0\n")
        self.enterContext(patch.object(hgc, "INPUTS", hgc.digest(inputs)))
        self.enterContext(patch.object(single, "HISTORY", hgc.digest(prior)))
        self.first = self.root/hgc.FIRST
        self.first.mkdir()
        store.put(self.first/hgc.FENCE, dict(campaign=hgc.RUN, owner_sha256=hgc.OWNER, prefix=prefix,
                                             first=hgc.FIRST, select=1, begin=3, warmups=0, measurements=1))
        self.enterContext(patch.object(hgc, "CONTRACT", store.sha(self.first/hgc.FENCE)))
        self.send.reset_mock()

    def call(self, where, action, unit="probe", data=None, payload=b""):
        helper = store.storage if where == "storage" else store.hgc
        with patch.object(store.sys, "stdin") as source, contextlib.chdir(self.work):
            source.buffer = io.BytesIO(payload)
            return helper(action, hgc.RUN, hgc.PACKAGE, unit, data)

    def transfer(self, unit, meta):
        with patch.object(store.sys, "stdout") as out:
            out.buffer = io.BytesIO()
            self.call("hgc", "stream", unit, meta)
            data = out.buffer.getvalue()
        self.call("storage", "receive", unit, meta, data)

    def schedule(self, where, action, unit="probe", data=None, payload=b""):
        self.assertEqual(where, "hgc")
        if action == "status":
            return hgc.snapshot(self.root)
        self.assertEqual(action, "submit")
        return hgc.submit(self.root, unit, data, payload)

    def stage(self, stage, unit, job):
        result = self.work/("result-"+unit)
        result.mkdir()
        r = dict(status="ok")
        if unit == "probe":
            r["probe"] = hgc.PACKAGE
        elif unit == "build":
            r["mintx"] = hgc.BINARY
            store.create(result/"mintx", b"binary")
        else:
            batch = stage.name
            run = unit[3:] if unit.startswith("qc-") else batch.split("-")[0]
            row = self.rows[run]
            r.update({k: row[k] for k in ("run", "group", "accession", "index_sha256",
                                         "reference_comparison")})
            samples = dict(row["prior_qc"]["samples"], **{"5000000": dict(sha256=["L", "R"])})
            r.update(qc=dict(run=run, raw=row["raw"], seed=plan.SEED, status="ok", shortfall=0,
                             passing=row["prior_qc"]["pairs"], total=row["prior_qc"]["pairs"],
                             samples=samples), image=plan.IMAGE, versions={"mintx-v3": [hgc.BINARY, "mintx 0.3.11"]},
                     expression=dict(eligible=2, eligible_sha256=plan.digest(b"ids")))
            if unit.startswith("qc-"):
                store.create(result/"eligible.json", b"ids")
            else:
                tool, trial = batch.split("-", 1)[1], int(unit[-1])
                spec = self.frozen["external"].get(tool, dict(sha256=hgc.BINARY, version="mintx 0.3.11"))
                r.update(trial=trial, warmup=trial == 0)
                # Later successes cannot replace this first scored failure.
                if unit == "SRR12023559-mintx-v3.1":
                    r["status"] = "timeout"
                else:
                    (result/"assemblies").mkdir()
                    store.create(result/"assemblies"/(tool+".fa"), b"asm")
                    if trial:
                        r["quality"] = dict(records=1, partial=0, properly_paired=4,
                                            chimera_candidates=0, chimera_candidate_sequences=0)
                r["metrics"] = dict(tool=tool, status=r["status"], version=spec["version"],
                                    tool_sha256=spec["sha256"], assembly_sha256=plan.digest(b"asm"),
                                    left_sha256="L", right_sha256="R", seconds=str(10-trial),
                                    cpu_seconds="2", peak_rss_bytes="3", peak_work_bytes="4",
                                    sampled_group_rss_bytes="5", runner_sha256=self.frozen["hashes"][plan.RUNNER])
        store.put(result/"report.json", r)
        store.put(result/"environment.json", dict(cpu="xeon", queue="mjobs.q", slots=4))
        store.stage_result(result, stage, dict(run=hgc.RUN, lock=hgc.PACKAGE, job=job, unit=unit))
        return store.load(result/"report.json")

    def node(self, cmd, cwd):
        self.assertEqual(cmd[:5], ["qsub", "-terse", "-cwd", "-S", "/bin/bash"])
        self.assertEqual(cmd[6:12], ["mjob,cpu_arch=xeon,mem_req=5G,s_vmem=5G,h_rt=17:00:00",
                                     "-pe", "def_slot", "4", "-q", "mjobs.q"])
        self.assertEqual(cmd[-7:-2], ["node.3.sh", cwd.name, hgc.PACKAGE, "3", hgc.BINARY])
        self.assertEqual(cmd[-1], hgc.CPU)
        self.assertEqual((cwd/"node.3.sh").read_bytes(), self.relay.script)
        job = str(2000+self.qsub.call_count)
        self.stage(cwd, cwd.name+".3", job)
        store.create(cwd/"exit.3", b"0\n")
        return (job+"\n").encode()

    def run_relay(self, live=True):
        single.campaign(self.relay, self.remote, self.frozen, live)

    def test_complete_then_resume_without_replays(self):
        self.run_relay()
        rows = [json.loads(line) for line in self.log.getvalue().splitlines() if line.startswith("{")]
        self.assertEqual([r["selected"] for r in rows], [b+".1" for b in self.batches[18:22]] +
                         [b+".3" for b in self.batches[22:]])
        self.assertEqual(rows[0]["status"], "timeout")
        self.assertIsNone(rows[0]["quality"])
        self.assertEqual(len(list((self.archive/hgc.RUN).glob("*.verified"))), 94)
        self.assertFalse(list(self.root.glob("*/*.zip")))
        self.assertFalse(list(self.first.glob("*.0.*")))
        self.run_relay()
        self.assertEqual(self.qsub.call_count, 60)
        self.assertEqual(self.send.call_count, 60)

    def test_first_single_lost_transfer_then_resume_same_job(self):
        self.send.side_effect = OSError("transfer dropped")
        with self.assertRaisesRegex(OSError, "dropped"):
            self.run_relay()
        self.assertEqual(self.qsub.call_count, 1)
        self.assertTrue((self.first/(hgc.FIRST+".3.zip")).is_file())
        self.assertFalse((self.first/(hgc.FIRST+".3.ack")).exists())
        self.send.side_effect = self.transfer
        self.qsub.side_effect = OSError("next submission")
        with self.assertRaisesRegex(OSError, "next submission"):
            self.run_relay()
        self.assertEqual(self.qsub.call_args.kwargs["cwd"].name, self.batches[23])
        self.assertEqual(self.relay.verify(hgc.FIRST+".3")["job"], "2001")

    def test_running_first_job_and_late_exit(self):
        # Lose the controller after id.3 but before the first ready record.
        self.qsub.side_effect = [b"2001\n"]
        with patch.object(subprocess, "run", return_value=subprocess.CompletedProcess([], 0)) as alive:
            with self.assertRaisesRegex(AssertionError, "unexpected wait"):
                self.run_relay()
            self.assertEqual(alive.call_args.args[0], ["qstat", "-j", "2001"])
        self.active.return_value = [("2001", "r")]
        unit = hgc.FIRST+".3"
        events = []

        def progress(seconds):
            self.assertEqual(seconds, 15)
            if not events:
                self.stage(self.first, unit, "2001")
                events.append("ready")
            else:
                self.assertEqual(events, ["ready"])
                self.assertTrue((self.first/(unit+".ack")).exists())
                self.assertFalse((self.first/(unit+".zip")).exists())
                store.create(self.first/"exit.3", b"0\n")
                self.active.return_value = []
                events.append("exit")

        single.time.sleep.side_effect = progress
        self.qsub.side_effect = OSError("next submission")
        with patch.object(subprocess, "run", return_value=subprocess.CompletedProcess([], 0)):
            with self.assertRaisesRegex(OSError, "next submission"):
                self.run_relay()
        self.assertEqual(events, ["ready", "exit"])
        self.assertEqual([c.kwargs["cwd"].name for c in self.qsub.call_args_list], self.batches[22:24])

    def test_no_submit_if_receipts_change_after_replay(self):
        def race(where, action, unit="probe", data=None, payload=b""):
            if action == "submit":
                (self.root/"build/build.ack").write_text("{}")
            return self.schedule(where, action, unit, data, payload)

        self.remote.call.side_effect = race
        with self.assertRaises((KeyError, ValueError)):
            self.run_relay()
        self.qsub.assert_not_called()
        self.assertEqual(list(self.first.iterdir()), [self.first/hgc.FENCE])

    def test_reject_wrong_cpu_and_warmup(self):
        unit = self.batches[18]+".1"
        state = self.relay.call("hgc", "poll", unit)
        item = self.relay.call("storage", "verify", unit, state["meta"])
        run = item["report"]["run"]
        inputs = {run: base.fingerprint(item["report"])}
        with patch.dict(item["environment"], cpu="other"):
            with self.assertRaisesRegex(ValueError, "CPU"):
                single.validate(item, 18, unit, self.frozen, self.rows, inputs)
        with patch.dict(item["report"], warmup=True):
            with self.assertRaisesRegex(ValueError, "wrong trial"):
                single.validate(item, 18, unit, self.frozen, self.rows, inputs)

    def test_ambiguous_first_submission_never_retried(self):
        self.qsub.side_effect = subprocess.TimeoutExpired("qsub", 10)
        with self.assertRaises(subprocess.TimeoutExpired):
            self.run_relay()
        with self.assertRaisesRegex(ValueError, "uncertain submission"):
            self.run_relay()
        self.qsub.assert_called_once()

    def test_legacy_poll_and_submit_cannot_pass_reservation(self):
        with self.assertRaisesRegex(ValueError, "uncertain submission"):
            self.call("hgc", "poll", hgc.FIRST+".0")
        with self.assertRaises(FileExistsError):
            self.call("hgc", "submit", hgc.FIRST+".0", [], self.relay.script)
        self.qsub.assert_not_called()

    def test_changed_cutover_blocks_even_readback(self):
        (self.first/hgc.FENCE).write_text("{}")
        with self.assertRaisesRegex(ValueError, "changed single"):
            self.run_relay()
        self.qsub.assert_not_called()

    def test_modified_prior_ack(self):
        (self.root/"probe/probe.ack").write_text("{}")
        with self.assertRaises((ValueError, KeyError)):
            self.run_relay()
        self.qsub.assert_not_called()

    def test_archive_corruption_blocks_new_work(self):
        next((self.archive/hgc.RUN).glob("probe.*.zip")).write_bytes(b"x")
        with self.assertRaisesRegex(ValueError, "archive hash"):
            self.run_relay()
        self.qsub.assert_not_called()

    def test_read_only_check_and_mount_failure(self):
        self.run_relay(False)
        self.send.assert_not_called()
        with patch.object(store, "mount", return_value="wrong"):
            with self.assertRaisesRegex(ValueError, "mount"):
                self.run_relay()
        self.qsub.assert_not_called()

    def test_exit_failure_never_submits(self):
        (self.root/self.batches[21]/"exit").write_text("75")
        with self.assertRaisesRegex(ValueError, "exit 75"):
            self.run_relay()
        self.qsub.assert_not_called()

    def test_only_known_active_job(self):
        self.active.return_value = [("1021", "r"), ("3333", "qw")]
        with self.assertRaisesRegex(ValueError, "unexpected active"):
            self.run_relay()
        self.qsub.assert_not_called()


class Control(unittest.TestCase):
    def test_duplicate_launch_refused(self):
        with patch.object(subprocess, "run", return_value=subprocess.CompletedProcess([], 0)) as run:
            with self.assertRaisesRegex(ValueError, "registered"):
                single.launch()
            run.assert_called_once()

    def test_serve_requires_launchd_ownership(self):
        with patch.object(os, "getppid", return_value=1), patch.object(
                subprocess, "check_output", return_value='"PID" = 0;'):
            with self.assertRaisesRegex(ValueError, "own"):
                single.guard()

    def test_pinned_bash_loop_executes_only_scored_trial_and_tagged_exit(self):
        script = base.NODE.read_text()
        self.assertEqual(plan.digest(script.encode()), hgc.SCRIPT)
        # Actual bootstrap, EXIT trap and trial loop, substituting the payload.
        header = script[:script.index("[[ $QUEUE")]
        loop = script[script.index("    for ((trial=begin;") : script.rindex("fi\n")]
        with tempfile.TemporaryDirectory() as tmp:
            stage = Path(tmp)/hgc.RUN/hgc.FIRST
            (stage/"bench/result").mkdir(parents=True)
            fixture = """
run=${batch%%-*}
tool=${batch#*-}
inside() { echo "$*"; }
handoff() { echo "$unit" > "$stage/sent"; }
"""
            subprocess.run(["bash", "-c", header+fixture+loop, "node.3.sh", stage.name,
                            hgc.PACKAGE, "3"], cwd=stage, check=True, capture_output=True)
            self.assertEqual((stage/"sent").read_text().strip(), stage.name+".3")
            self.assertEqual((stage/"bench/finished-3/trial.log").read_text().strip(),
                             "trial SRR8306012 rnaspades 3")
            self.assertEqual((stage/"exit.3").read_text(), "0\n")
            self.assertFalse((stage/"exit").exists())
