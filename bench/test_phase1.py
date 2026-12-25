"""Local tests never contact a scheduler, storage service or SSH agent."""
import gzip
import hashlib
import io
import json
import os
import plistlib
import shutil
from pathlib import Path
import subprocess
import tarfile
import tempfile
import unittest
from unittest.mock import patch
import zipfile

import phase1
from phase1_fixture import use_frozen_project
import phase1_plan as plan
import phase1_relay
import phase1_store as store
import phase1_worker as worker


class Temp(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()


class Contract(unittest.TestCase):
    def test_panel_and_allowlist(self):
        use_frozen_project(self)
        p = plan.audit()
        self.assertEqual((p["prior_pairs"], p["prior_bytes"]), (159667233, 21596401979))
        self.assertEqual(sum(r["reference_comparison"] == "exploratory" for r in p["samples"]), 5)
        batches = list(plan.jobs(p))
        self.assertEqual(batches[:2], ["probe", "build"])
        self.assertTrue(all(x.startswith("qc-") for x in batches[2:18]))
        self.assertEqual(len(batches), 82)
        self.assertEqual(len({u for b in batches for u in phase1.units(b)}), 274)
        self.assertEqual({(s["run"] + "-" + m) for s in p["samples"] for m in plan.TOOLS},
                         set(batches[18:]))
        package = phase1.bundle(p)
        self.assertEqual(package, phase1.bundle(p))
        with tarfile.open(fileobj=io.BytesIO(package)) as tar:
            checks = tar.extractfile("files.sha").read().decode().splitlines()
            self.assertEqual(len(checks)+1, len(tar.getnames()))
            for line in checks:
                h, name = line.split("  ")
                self.assertEqual(h, plan.digest(tar.extractfile(name).read()))
                self.assertFalse(name.startswith(("work/", ".git", ".agents")))
        p["samples"][0]["shortfall"] = 1
        with self.assertRaisesRegex(ValueError, "shortfall"):
            list(plan.jobs(p))

    def test_audit_rejects_changed_source(self):
        root = use_frozen_project(self)
        plan.audit()
        with (root/"Cargo.toml").open("ab") as manifest:
            manifest.write(b"\n# changed\n")
        with self.assertRaisesRegex(ValueError, "Mintx source changed"):
            plan.audit()

    def test_no_unsafe_names(self):
        for alias in ["-F", "host;id", "x@host", "localhost/foo", phase1.HGC]:
            with self.assertRaises(ValueError):
                phase1.Relay(alias, "mintx-phase1-"+"a"*24, b"test")
        with self.assertRaises(ValueError):
            phase1.Relay("storage", "../existing", b"test")


class Reads(Temp):
    def setup_run(self, keys, flags=None):
        self.files = [self.root/f"mate{i}.gz" for i in (1, 2)]
        for i, file in enumerate(self.files, 1):
            with gzip.open(file, "wt") as out:
                for j, k in enumerate(keys):
                    flag = flags[j] if flags else "N"
                    out.write(f"@spot{k}/{i} {i}:{flag}:0:1\nACGT\n+\n!!!!\n")
        self.row = dict(run="test", raw=self.hashes(), prior_qc=dict(
            pairs=len(keys), lengths=[{"4": len(keys)}]*2, samples={}))
        self.out = self.root/"reads"

    def hashes(self):
        return [dict(bytes=p.stat().st_size, sha256=plan.sha(p),
                     md5=hashlib.md5(p.read_bytes()).hexdigest()) for p in self.files]

    def prepare(self):
        return worker.prepare(self.files, self.row, self.out, 2, 5)

    def test_short_and_failed_filter(self):
        self.setup_run(range(5), flags="NNYNN")
        self.assertEqual(self.prepare()["shortfall"], 1)
        self.assertFalse(self.out.exists())
        self.setup_run(range(6), flags="NNYNNN")
        self.assertEqual(self.prepare()["status"], "population_changed")
        self.assertFalse(self.out.exists())

    def test_depth_and_nested_check(self):
        self.setup_run(range(12))
        prior = worker.sampler.sample(self.files, [m["md5"] for m in self.row["raw"]],
                                      self.root/"old", small=2, large=5)
        self.row["prior_qc"]["samples"]["2"] = prior["samples"][2]
        self.assertEqual(self.prepare()["status"], "ok")
        for i in (1, 2):
            def ids(size):
                return [int(s.split("/")[0][5:]) for s in
                        (self.out/f"{size}_{i}.fq").read_text().splitlines()[::4]]
            self.assertEqual(len(ids(5)), 5)
            self.assertEqual(ids(5), sorted(set(ids(5))))
            self.assertTrue(set(ids(2)) <= set(ids(5)))
        with self.assertRaises(FileExistsError):
            self.prepare()
        self.out = self.root/"wrong"
        self.row["prior_qc"]["samples"]["2"]["bases"] += 1
        with self.assertRaisesRegex(ValueError, "nested"):
            self.prepare()

    def test_reject_duplicate_or_changed_mates(self):
        self.setup_run([1, 2, 2, 3, 4])
        with self.assertRaisesRegex(ValueError, "duplicate"):
            self.prepare()
        self.setup_run(range(6))
        self.files[0].write_bytes(self.files[1].read_bytes())
        with self.assertRaisesRegex(ValueError, "identity"):
            self.prepare()
        self.row["raw"] = self.hashes()
        with self.assertRaisesRegex(ValueError, "wrong mate"):
            self.prepare()

    def test_truncated_or_invalid(self):
        self.setup_run(range(5))
        self.files[1].write_bytes(self.files[1].read_bytes()[:-5])
        self.row["raw"] = self.hashes()
        with self.assertRaises(EOFError):
            self.prepare()
        self.setup_run(range(5))
        with gzip.open(self.files[1], "wt") as f:
            f.write("@spot0/2\nAA\n+\nI\n")
        self.row["raw"] = self.hashes()
        with self.assertRaisesRegex(ValueError, "invalid FASTQ"):
            self.prepare()


class Quality(Temp):
    def test_frozen_salmon_selection_and_separate_qc_inputs(self):
        saved = Path.cwd()
        self.addCleanup(os.chdir, saved)
        panel = self.root/"panel"
        qc = self.root/"qc-SRR1"
        sample = self.root/"SRR1-mintx-v3"
        for d in [qc, sample, panel/"data", panel/"index/1/idx", panel/"refs/a"]:
            d.mkdir(parents=True)
        for name in ["data/SRR1_1.fastq.gz", "data/SRR1_2.fastq.gz", "index/1/idx/file",
                     "index/1/nuclear.txt", "refs/a/genomic.fna.gz", "refs/a/rna.fna.gz"]:
            (panel/name).write_bytes(b"input")
        h = plan.digest(b"input")
        row = dict(run="SRR1", accession="a", organism="eukaryote", position=1,
                   raw=[dict(sha256=h)]*2)
        ref = dict(annotation=dict(index={"idx/file":h}, nuclear_sha256=h),
                   reference=dict(inputs={n:dict(sha256=h) for n in ("genomic.fna.gz","rna.fna.gz")}))
        with patch.object(worker.sp, "run", side_effect=lambda cmd,check: shutil.copyfile(*cmd[-2:])):
            os.chdir(qc)
            worker.stage(panel, row, ref, qc)
            self.assertTrue(Path("db/idx/file").exists())
            self.assertFalse(Path("rna.fna.gz").exists())
            worker.save("eligible.json", ["one", "two"])
            expected = plan.sha("eligible.json")
            os.chdir(sample)
            worker.stage(panel, row, ref, sample)
            self.assertTrue(Path("rna.fna.gz").exists())
            self.assertFalse(Path("db").exists())
            self.assertEqual(expected, plan.sha("eligible.json"))
            def fingerprint(h):
                return worker.fingerprint(dict(qc={}, versions={}, expression=dict(eligible_sha256=h)))
            Path("eligible.json").write_bytes(b"[]")
            self.assertNotEqual(fingerprint(expected), fingerprint(plan.sha("eligible.json")))

    def test_partial_excludes_any_full_hit_and_ties(self):
        paf = self.root/"rna"
        genome = self.root/"genome"
        paf.write_text("".join(f"{q}\t200\t0\t200\t+\t{t}\t{n}\t0\t200\t190\t200\t60\n"
                               for q,t,n in [("A","t",200), ("A","partial",300), ("B","t",200),
                                             ("C","partial",300), ("D","ineligible",300)]))
        genome.write_text("A\t400\t0\t200\t+\tt\t500\t0\t200\t200\t200\t60\n"
                          "A\t400\t200\t400\t+\tu\t500\t0\t200\t200\t200\t60\n")
        r = worker.euk_metrics(paf, genome, {"t","partial"}, 4)
        self.assertEqual((r["bi90"]["one_to_one"], r["partial"]), (1, 1))
        self.assertAlmostEqual(r["bi90"]["f1_percent"], 200/6)
        self.assertEqual(int(r["chimera_candidate_sequences"]), 1)

    def test_cds_recovery(self):
        bed, depth, fa, paf = (self.root/k for k in ["cds", "depth", "fa", "paf"])
        bed.write_text("c\t0\t100\tgene\n")
        depth.write_text("".join(f"c\t{i+1}\t1\t1\n" for i in range(80)))
        fa.write_text(">q\n"+"A"*400+"\n")
        paf.write_text("q\t400\t0\t200\t+\tc\t400\t0\t200\t200\t200\t60\tcg:Z:200=\n"
                       "q\t400\t200\t400\t-\tc\t400\t200\t400\t200\t200\t60\tcg:Z:200=\n")
        r = worker.pro.score(fa, bed, depth, paf)
        self.assertEqual((r["eligible"], r["recovery"], r["chimera_candidates"]), (1, 1, 1))


class Storage(Temp):
    def setUp(self):
        super().setUp()
        self.stage, self.archive, self.result = [self.root/d for d in ("stage", "archive", "result")]
        for d in (self.stage, self.archive, self.result):
            d.mkdir()
        store.put(self.result/"report.json", dict(status="ok"))
        store.put(self.result/"environment.json", dict(cpu="test"))
        self.identity = dict(unit="probe", run="mintx-phase1-"+"a"*24, lock="f"*64, job="42")
        store.stage_result(self.result, self.stage, self.identity)
        self.record = store.load(self.stage/"probe.ready")
        self.meta = self.record["meta"]
        self.payload = self.stage/"probe.zip"
        self.data = self.payload.read_bytes()

    def receive(self):
        return store.receive(self.archive, self.meta, io.BytesIO(self.data))["receipt"]

    def release(self, receipt):
        return store.release(self.stage, "probe", self.record, receipt)

    def test_partial_retry_verify_and_cleanup(self):
        unrelated = self.stage/"previous"
        unrelated.write_text("safe")
        with self.assertRaises(ValueError):
            store.receive(self.archive, self.meta, io.BytesIO(self.data[:-1]))
        self.assertTrue(self.payload.exists())
        self.assertFalse((self.archive/"probe.verified").exists())
        receipt = self.receive()
        self.assertEqual(self.receive(), receipt)
        self.assertEqual(len(list(self.archive.glob("*.zip"))), 2)
        self.assertEqual(store.receive(self.archive, self.meta, None)["receipt"], receipt)
        self.assertTrue(self.release(receipt)["clean"])
        self.assertTrue(self.release(receipt)["clean"])
        self.assertFalse(self.payload.exists())
        self.assertEqual(unrelated.read_text(), "safe")

    def test_corrupt_destination_and_conflicts(self):
        receipt = self.receive()
        changed = dict(self.meta, sha256="1"*64)
        with self.assertRaises(ValueError):
            store.receive(self.archive, changed, io.BytesIO(self.data))
        (self.archive/receipt["file"]).write_bytes(b"wrong")
        with self.assertRaises(ValueError):
            store.receive(self.archive, self.meta, None)
        with self.assertRaises(ValueError):
            self.release(dict(receipt, meta=changed))
        self.assertTrue(self.payload.exists())

    def test_qc_archive_binds_denominator(self):
        store.put(self.result/"eligible.json", ["one"])
        (self.result/"report.json").write_text(json.dumps(dict(
            status="ok", expression=dict(eligible_sha256="a"*64))))
        with self.assertRaisesRegex(ValueError, "denominator"):
            store.pack(self.result, self.root/"qc.zip", dict(self.identity, unit="qc-SRR1"))

    def test_verify_rejects_different_endpoint_records(self):
        relay = phase1.Relay("storage", self.identity["run"], b"package")
        receipt = self.receive()
        state = dict(state="archived", pending=False, meta=self.meta, ack=receipt)
        with patch.object(relay, "call", side_effect=[
                state, dict(receipt=dict(receipt, file="unexpected"))]):
            with self.assertRaisesRegex(ValueError, "records differ"):
                relay.verify("probe")
        with patch.object(relay, "call", return_value=dict(state, pending=True)) as calls:
            with self.assertRaisesRegex(ValueError, "cleanup"):
                relay.verify("probe")
            self.assertEqual(calls.call_count, 1)

    def test_manifest_not_just_transport(self):
        bad = self.root/"wrong.zip"
        with zipfile.ZipFile(bad,"x") as z:
            z.writestr("report.json", "{}")
            z.writestr("manifest.json",json.dumps(dict(identity=self.identity, files={"report.json":"a"*64})))
        with self.assertRaisesRegex(ValueError, "member hash"):
            store.verify_zip(bad, dict(self.meta, sha256=store.sha(bad), size=bad.stat().st_size))

    def test_replaced_source_never_deleted(self):
        receipt = self.receive()
        self.payload.write_bytes(b"new data")
        with self.assertRaises(ValueError):
            self.release(receipt)
        self.payload.unlink()
        self.payload.symlink_to(self.archive/receipt["file"])
        with self.assertRaises(ValueError):
            self.release(receipt)
        self.assertTrue(self.payload.is_symlink())

    def test_local_filesystem_not_qnap(self):
        with patch.object(store,"directory"), patch.object(store.sp, "check_output",
                                                           return_value="/ ext4 /dev/sda1"):
            with self.assertRaisesRegex(ValueError,"network mount"):
                store.mount()

    def test_relay_resume_after_lost_ack(self):
        relay = phase1.Relay("storage", self.identity["run"], b"package")
        receipt = self.receive()
        with patch.object(relay,"call",side_effect=[dict(receipt=receipt),
                              dict(clean=True,sha256=self.meta["sha256"])]) as calls:
            relay.archive("probe",dict(meta=self.meta,pending=False))
        self.assertEqual([c.args[1] for c in calls.call_args_list], ["verify","release"])

    def test_failed_transfer_freezes_dispatch(self):
        relay = phase1.Relay("storage", self.identity["run"], b"package")
        with patch.object(relay,"call",return_value=dict(state="ready",pending=True,
                                                       meta=self.meta)) as calls, \
             patch.object(relay,"transfer",side_effect=OSError("lost connection")):
            with self.assertRaises(OSError):
                list(relay.execute("probe", [], "disk"))
        self.assertEqual([c.args[1] for c in calls.call_args_list], ["poll"])

    def test_failed_health_no_qsub(self):
        relay = phase1.Relay("storage", self.identity["run"], b"package")
        with patch.object(relay, "call", side_effect=[dict(state="absent"), OSError()]) as calls:
            with self.assertRaises(OSError):
                list(relay.execute("build", [], "disk"))
        self.assertEqual([c.args[1] for c in calls.call_args_list], ["poll", "health"])



class Recovery(Temp):
    def test_container_rejects_even_unrelated_lustre_mount(self):
        clean = "\n".join(f"{i} 1 8:1 /work {path} {mode} - xfs /dev/local rw"
                          for i,(path,mode) in enumerate([("/bench","rw"),("/project","ro"),
                                                        ("/localhome","rw")],2))
        worker.check_mounts(clean)
        with self.assertRaisesRegex(ValueError, "shared filesystem"):
            worker.check_mounts(clean+"\n9 1 1:1 / /other ro - lustre server rw")
        with self.assertRaisesRegex(ValueError, "read-only"):
            worker.check_mounts(clean.replace("/project ro","/project rw"))
        with self.assertRaisesRegex(ValueError, "local mount"):
            worker.check_mounts(clean.replace("/localhome","/elsewhere"))
        with self.assertRaises(ValueError):
            worker.check_mounts("")

    def test_mac_job_is_resume_only_and_does_not_restart(self):
        use_frozen_project(self)
        run = "mintx-phase1-02"+"1"*22
        owner = dict(lock=plan.digest(phase1.bundle(plan.audit())))
        with patch.object(phase1.Relay, "call", return_value=dict(owner=owner)) as call, \
             patch.object(subprocess, "run") as bootstrap:
            phase1_relay.launch(run, self.root)
            call.assert_called_once_with("hgc", "status")
            job = plistlib.loads((self.root/"job.plist").read_bytes())
            self.assertIn("resume", job["ProgramArguments"])
            self.assertNotIn("start", job["ProgramArguments"])
            self.assertEqual(job["ProgramArguments"][-1],run)
            self.assertTrue(job["LaunchOnlyOnce"])
            self.assertFalse(job["KeepAlive"])
            self.assertEqual(bootstrap.call_args.args[0][1],"bootstrap")
            with self.assertRaises(FileExistsError):
                phase1_relay.launch(run, self.root)
            bootstrap.assert_called_once()

    def test_redirected_shell_failure_archives_once_and_keeps_status(self):
        # Exercise the node's actual Bash traps and failure handler without SGE.
        # Stand in for the container and handoff at their process boundaries.
        node = phase1.NODE.read_text()
        traps = node[:node.index("[[ $QUEUE")]
        archive = node[node.index("archive_failure()"):node.index("if [[ $batch == probe")]
        inside = node[node.index("inside()"):node.index("\n}",node.index("inside()"))+2]
        root = self.root/("mintx-phase1-"+"b"*24)
        for phase,command,code in [("prepare",'inside prepare SRR1 > bench/result/prepare.log 2>&1',33),
                                   ("modules","exit 12",12), ("stage","(exit 41)",41)]:
            with self.subTest(phase=phase):
                stage = root/("qc-"+phase)
                stage.mkdir(parents=True)
                fixture = """
work=$PWD/local
mkdir -p "$work/bench/result"
cd "$work"
handoff() { echo sent > "$stage/sent"; }
export APPTAINER_BIND=/unexpected
export PATH="$work:$PATH"
cat > "$work/apptainer" <<'SH'
#!/bin/bash
[[ -z ${APPTAINER_BIND+x} && $APPTAINERENV_OMP_NUM_THREADS == 4 ]] || exit 90
echo container-diagnostic >&2
exit 33
SH
chmod 700 "$work/apptainer"
"""
                body = "\n".join([traps,fixture,archive,inside,"phase="+phase,command,"exit 0"])
                proc = subprocess.run(["bash","-c",body,"test",stage.name,"a"*64,"0"],
                                      cwd=stage,capture_output=True,text=True)
                self.assertEqual(proc.returncode,code,proc.stderr)
                self.assertIn("phase="+phase,proc.stderr)
                self.assertEqual((stage/"exit").read_text().strip(),str(code))
                self.assertEqual((stage/"sent").read_text(),"sent\n")
                result = stage/"local/bench/result"
                report = store.load(result/"report.json")
                self.assertEqual(report["status"],"infra_failed")
                self.assertEqual(report["returncode"],code)
                self.assertEqual(report["phase"],phase)
                if phase == "prepare":
                    self.assertGreater(report["line"],0)
                    self.assertIn("container-diagnostic",(result/"prepare.log").read_text())


class Connections(unittest.TestCase):
    def setUp(self):
        self.relay = phase1.Relay("storage", "mintx-phase1-"+"a"*24, b"package")
        self.dropped = subprocess.CompletedProcess([], 255, stdout=b"partial")
        self.timeout = subprocess.TimeoutExpired("ssh", 180)

    def test_transient_reads_retry_with_backoff(self):
        for endpoint, action in sorted(phase1.READS):
            with self.subTest(action=action), patch.object(phase1.time, "sleep") as sleep, \
                 patch.object(subprocess, "run", side_effect=[
                     self.dropped, self.timeout, subprocess.CompletedProcess([], 0, stdout=b'{"ok":1}')
                 ]) as run:
                self.assertEqual(self.relay.call(endpoint, action), {"ok":1})
                self.assertEqual(run.call_count, 3)
                self.assertEqual([c.args[0] for c in sleep.call_args_list], [5,15])

    def test_poll_stops_after_bounded_retries_or_remote_error(self):
        for result, count in [(self.dropped, len(phase1.READ_BACKOFF)+1),
                              (subprocess.CompletedProcess([], 1), 1),
                              (subprocess.CompletedProcess([], 0, stdout=b"invalid"), 1)]:
            with patch.object(phase1.time, "sleep"), patch.object(subprocess, "run", return_value=result) as run:
                with self.assertRaises(ValueError):
                    list(self.relay.execute("probe", [], "disk"))
                self.assertEqual(run.call_count, count)

    def test_no_blind_retry_even_on_timeout(self):
        for endpoint, actions in [("hgc", ["install","submit","release"]),
                                  ("storage", ["init","health","receive"])]:
            for action in actions:
                for result in (self.timeout, self.dropped):
                    with self.subTest(action=action), patch.object(subprocess, "run", side_effect=[result]) as run:
                        with self.assertRaisesRegex(ValueError, "Reconcile"):
                            self.relay.call(endpoint, action)
                        self.assertEqual(run.call_count, 1)


class Integration(Temp):
    def test_mock_scheduler_real_archive_round_trip(self):
        work = self.root/"work"
        archive = self.root/"storage"
        work.mkdir()
        archive.mkdir()
        relay = phase1.Relay("storage", "mintx-phase1-"+"b"*24, b"frozen")
        run = work/relay.run
        requests = []
        saved = Path.cwd()
        self.addCleanup(os.chdir, saved)

        def call(where, action, unit="probe", data=None, payload=b""):
            helper = store.storage if where == "storage" else store.hgc
            requests.append(action)
            with patch.object(store.sys, "stdin") as inp:
                inp.buffer = io.BytesIO(payload)
                try:
                    return helper(action, relay.run, relay.lock, unit, data)
                finally:
                    os.chdir(saved)

        def transfer(unit, meta):
            with patch.object(store.sys, "stdout") as out:
                out.buffer = io.BytesIO()
                call("hgc","stream",unit,meta)
                raw = out.buffer.getvalue()
            call("storage","receive",unit,meta,raw)

        def node():
            stage = run/"probe"
            result = self.root/"result"
            result.mkdir()
            store.put(result/"report.json",dict(status="ok",probe=relay.lock))
            store.put(result/"environment.json",dict(queue="mjobs.q",slots=4))
            store.stage_result(result,stage,dict(run=relay.run,unit="probe",job="71",lock=relay.lock))
            (stage/"exit").write_text("0")
            with self.assertRaises(FileNotFoundError):
                call("hgc","submit","build",[],relay.script)

        with (patch.object(store,"WORK",work), patch.object(store,"ARCHIVE",archive),
              patch.object(store,"mount",return_value="disk"),
              patch.object(store.sp,"check_output",return_value=b"71\n") as qsub,
              patch.object(relay,"call",side_effect=call),
              patch.object(relay,"transfer",side_effect=transfer),
              patch.object(phase1,"time") as controller_time):
            controller_time.sleep.side_effect = lambda seconds: node()
            relay.install(["probe","build"])
            verified, = relay.execute("probe", [], "disk")
            self.assertEqual(verified["report"]["probe"], relay.lock)
            self.assertLess(requests.index("verify"), requests.index("release"))
            self.assertFalse((run/"probe/probe.zip").exists())
            self.assertFalse((run/"build").exists())
            check = relay.verify("probe")
            self.assertEqual(requests[-2:], ["poll","verify"])
            self.assertTrue(check["clean"])
            self.assertEqual(check["job"],"71")
            self.assertEqual(list(relay.execute("probe", [], "disk")), [verified])
            self.assertEqual(qsub.call_count,1)
            cmd = qsub.call_args.args[0]
            self.assertIn("mjobs.q",cmd)
            self.assertIn("cpu_arch=xeon",cmd[cmd.index("-l")+1].split(","))
            self.assertIn("def_slot",cmd)
            self.assertNotIn("-t",cmd)
            with self.assertRaises(FileExistsError):
                relay.install(["probe","build"])

    def test_all_conditions_summary_and_preserved_failures(self):
        use_frozen_project(self)
        p = plan.audit()
        package = phase1.bundle(p)
        relay = phase1.Relay("storage","mintx-phase1-"+"1"*24,package)
        done = []
        observations = []
        owner = dict(lock=relay.lock,batches=list(plan.jobs(p)),mount="disk")
        def execute(batch, args, mount):
            done.append(batch)
            self.assertEqual(mount, "disk")
            for unit in phase1.units(batch):
                r = dict(status="ok")
                if batch == "probe":
                    r["probe"] = relay.lock
                elif batch == "build":
                    r["mintx"] = "a"*64
                else:
                    run = batch[3:] if batch.startswith("qc-") else batch.split("-")[0]
                    r.update(run=run, versions={"mintx-v3":["a"*64,"mintx"]},
                             qc=dict(passing=plan.TARGET,run=run),expression=dict(eligible_sha256=run))
                    if not batch.startswith("qc-"):
                        i = int(unit[-1])
                        self.assertEqual(args[1], worker.fingerprint(r))
                        r.update(group="test",reference_comparison="exploratory",
                                 status="timeout" if i==2 else "ok",
                                 metrics=dict(seconds=str(10+i),tool=batch.split("-",1)[1],
                                              assembly_sha256=str(i)), quality=dict(records=i),
                                 trial=i,warmup=i==0)
                yield dict(report=r, environment=dict(cpu="test",queue="mjobs.q",slots=4),
                           receipt=dict(meta=dict(identity=dict(job="12"))))
        with (patch.object(relay,"call",side_effect=[dict(owner=owner),dict(mount="disk")]),
              patch.object(relay,"execute",side_effect=execute),
              patch("builtins.print",side_effect=lambda s,**kw: observations.append(json.loads(s)))):
            phase1.campaign(relay,p,False)
        self.assertEqual(done,owner["batches"])
        self.assertEqual(len(observations),64)
        for obs in observations:
            self.assertEqual(obs["statuses"],["ok","ok","timeout","ok"])
            self.assertEqual(obs["costs"]["seconds"],dict(n=2,median=12.,low=11.,high=13.))
            self.assertEqual([r["trial"] for r in obs["quality"]],[1,3])

    def test_timeout_resume_fenced_by_previous_ack(self):
        lock = "1"*64
        run = "mintx-phase1-"+"2"*24
        batch = "SRR1-rnabloom"
        stage = self.root/run/batch
        stage.mkdir(parents=True)
        store.put(stage.parent/"owner",dict(lock=lock,script=plan.digest(b"script"),batches=[batch]))
        (stage/"id").write_text("17")
        (stage/"exit").write_text("75")
        meta = dict(identity=dict(job="17",unit=batch+".0",lock=lock,run=run),status="ok",
                    sha256="3"*64,size=1)
        store.put(stage/(batch+".0.ready"),dict(meta=meta,stamp=[]))
        with (patch.object(store,"WORK",self.root), patch.object(store.sys,"stdin") as inp,
              patch.object(store.sp,"check_output",return_value=b"18") as qsub):
            def call(action, index):
                inp.buffer=io.BytesIO(b"script")
                return store.hgc(action,run,lock,batch+"."+str(index),[])
            self.assertEqual(call("poll",1)["state"],"absent")
            with self.assertRaises(FileNotFoundError):
                call("submit",1)
            store.put(stage/(batch+".0.ack"),dict(meta=meta))
            with self.assertRaises(FileNotFoundError):
                call("submit",1)
            store.put(stage/(batch+".0.accepted"),dict(meta=meta))
            self.assertEqual(call("submit",1),"18")
            self.assertEqual(call("poll",0)["job"],"17")
            self.assertEqual(call("poll",1)["job"],"18")
            with self.assertRaises(FileExistsError):
                call("submit",1)
            self.assertEqual(qsub.call_count,1)
        rows=[dict(trial=i,warmup=i==0,job=("17" if not i else "18"),status="ok",
                   group="test",reference_comparison="test",quality={},
                   metrics=dict(seconds="10",assembly_sha256="hash")) for i in range(4)]
        self.assertTrue(phase1.summarize(rows)["interrupted"])
        self.assertFalse(phase1.summarize(rows)["costs"])

    def test_cli_local_only(self):
        use_frozen_project(self)
        proc = subprocess.run([store.sys.executable,"-BS",phase1.ROOT/"bench/phase1.py","start"],
                              capture_output=True, text=True)
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("authorized --storage", proc.stderr)


if __name__ == "__main__":
    unittest.main()
