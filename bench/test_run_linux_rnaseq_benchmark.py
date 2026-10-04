from __future__ import annotations

import argparse
from contextlib import ExitStack
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import types
import unittest
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parent))
import linux_rnaseq_benchmark_inner as inner
import run_linux_rnaseq_benchmark as adapter


def gnu_time(wall="0:01.25", rss=12345, exit_status=0, signal=None):
    return ((f"Command terminated by signal {signal}\n" if signal else "")
            + f"\tElapsed (wall clock) time (h:mm:ss or m:ss): {wall}\n"
            + f"\tMaximum resident set size (kbytes): {rss}\n"
            + f"\tExit status: {exit_status}\n")


def cgroup_files(path, *, limit=adapter.MEMORY_LIMIT_BYTES, quota="800000 100000", oom=0):
    values = {"memory.current":"100000", "memory.peak":"90000000", "memory.max":str(limit),
              "memory.swap.max":"0", "cpu.max":quota,
              "memory.events":f"low 0\nhigh 0\nmax 0\noom {oom}\noom_kill {oom}\n",
              "memory.stat":"file 300\nnew_future_key 1\nanon 100\nkernel 200\n"}
    path.mkdir(exist_ok=True)
    for name, value in values.items():
        (path/name).write_text(value)


class ResourceParserTests(unittest.TestCase):
    def test_kib_rss_and_hour_clock_keep_cgroup_separate(self):
        result=inner.parse_gnu_time(gnu_time("1:02:03.50",1024))
        self.assertEqual(result["seconds"],3723.5)
        self.assertEqual(result["peak_rss_bytes"],1048576)

    def test_missing_or_duplicated_rss_never_uses_host_metric(self):
        for text in [gnu_time().replace("Maximum resident set size (kbytes)","Host Docker RSS"),
                     gnu_time()+"Maximum resident set size (kbytes): 999999\n"]:
            with self.assertRaises(ValueError):inner.parse_gnu_time(text)

    def test_invalid_clock_and_exit_fields_rejected(self):
        for text in [gnu_time("0:99.1"),gnu_time("nan"),gnu_time("1.5:00"),gnu_time().replace("Exit status: 0","Exit status: unknown")]:
            with self.assertRaises(ValueError):inner.parse_gnu_time(text)

    def test_signal_is_preserved_even_when_gnu_time_exit_zero(self):
        self.assertEqual(inner.parse_gnu_time(gnu_time(signal=9))["terminated_by_signal"],9)

    def test_cgroup_limits_units_and_key_based_stat(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory);cgroup_files(path)
            snapshot=inner.cgroup_snapshot(path)
            inner.validate_limits(snapshot,{"memory_limit_bytes":7*2**30,"cpu_cap":8})
            self.assertEqual(snapshot["memory_stat"]["anon"],100)
            self.assertEqual(snapshot["memory_peak_bytes"],90000000)
            with self.assertRaises(ValueError):inner.validate_limits(snapshot,{"memory_limit_bytes":8_214_585_344,"cpu_cap":8})

    def test_missing_oom_counters_or_unbounded_cpu_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory);cgroup_files(path)
            (path/"memory.events").write_text("low 0\nhigh 0\n")
            with self.assertRaises(ValueError):inner.cgroup_snapshot(path)
            cgroup_files(path,quota="max 100000")
            with self.assertRaises(ValueError):inner.cgroup_snapshot(path)


class ObserverTests(unittest.TestCase):
    def request(self, path):
        output=path/"result";output.mkdir();(output/"work").mkdir()
        source=path/"source.json";source.write_text(json.dumps({"source_tree_sha256":"a"*64}))
        data=path/"reads.fq";data.write_text("@a\nACGT\n+\nIIII\n")
        return {"result_directory":str(output),"working_directory":str(output/"work"),
                "temporary_directory":str(output/"work/tmp"),"home_directory":str(output/"work/tmp/home"),
                "inner_script_sha256":inner.sha256_file(Path(inner.__file__)),"image_source_manifest":str(source),
                "image_id":"sha256:"+"b"*64,"source_tree_sha256":"a"*64,"configuration_sha256":"c"*64,
                "verified_files":[{"path":str(data),"sha256":inner.sha256_file(data)}],
                "cpu_cap":8,"memory_limit_bytes":7*2**30,"command":["mock-assembler"],
                "cache_policy":adapter.CACHE_POLICY,"timeout_seconds":0,"work_size_poll_seconds":0.01}

    def test_inner_records_real_rss_not_cgroup_total(self):
        with tempfile.TemporaryDirectory() as directory, mock.patch.dict(os.environ):
            path=Path(directory);request=self.request(path);cg=path/"cg";cgroup_files(cg)
            def popen(command,**kwargs):
                self.assertEqual(command[:2],["/usr/bin/time","-v"])
                self.assertIn("--",command)
                Path(command[command.index("-o")+1]).write_text(gnu_time(rss=2048))
                return types.SimpleNamespace(pid=123,wait=lambda **kw:0)
            with mock.patch.object(inner.subprocess,"Popen",side_effect=popen):
                result=inner.observe(request,cgroup_root=cg)
            self.assertEqual(result["status"],"ok")
            self.assertEqual(result["peak_rss_bytes"],2*2**20)
            self.assertEqual(result["peak_cgroup_memory_bytes"],90000000)
            self.assertTrue(Path(request["result_directory"],"inner-result.json").exists())
            self.assertEqual(json.loads(Path(request["result_directory"],"cgroup-before.json").read_text())["memory_max_bytes"],7*2**30)
            self.assertTrue(Path(request["result_directory"],"cgroup-final.json").exists())

    def test_java_heap_profile_keeps_common_locale_and_owned_home(self):
        with tempfile.TemporaryDirectory() as directory, mock.patch.dict(os.environ):
            path=Path(directory);request=self.request(path);cg=path/"cg";cgroup_files(cg)
            request["tool_environment"]={"JAVA_TOOL_OPTIONS":"-Xmx6g","HOME":"/outside","LC_ALL":"ja_JP.UTF-8"}
            def popen(command,**kwargs):
                self.assertEqual(os.environ["JAVA_TOOL_OPTIONS"],"-Xmx6g")
                self.assertEqual(os.environ["HOME"],request["home_directory"])
                self.assertEqual(os.environ["LC_ALL"],"C")
                Path(command[command.index("-o")+1]).write_text(gnu_time())
                return types.SimpleNamespace(pid=123,wait=lambda **kw:0)
            with mock.patch.object(inner.subprocess,"Popen",side_effect=popen):result=inner.observe(request,cgroup_root=cg)
            self.assertEqual(result["status"],"ok")
            self.assertEqual(result["tool_environment"]["JAVA_TOOL_OPTIONS"],"-Xmx6g")

    def test_changed_input_or_source_prevents_process_start(self):
        for failure in ["input","source","limit"]:
            with tempfile.TemporaryDirectory() as directory:
                path=Path(directory);request=self.request(path);cg=path/"cg";cgroup_files(cg)
                if failure=="input":Path(request["verified_files"][0]["path"]).write_text("changed")
                elif failure=="source":Path(request["image_source_manifest"]).write_text(json.dumps({"source_tree_sha256":"d"*64}))
                else:cgroup_files(cg,limit=123)
                with mock.patch.object(inner.subprocess,"Popen") as launch:
                    result=inner.observe(request,cgroup_root=cg)
                self.assertEqual(result["status"],"observer_failed")
                launch.assert_not_called()

    def test_oom_increment_invalidates_zero_exit_tool(self):
        with tempfile.TemporaryDirectory() as directory, mock.patch.dict(os.environ):
            path=Path(directory);request=self.request(path);cg=path/"cg";cgroup_files(cg)
            def popen(command,**kwargs):
                Path(command[command.index("-o")+1]).write_text(gnu_time())
                def wait(**kw):cgroup_files(cg,oom=1);return 0
                return types.SimpleNamespace(pid=123,wait=wait)
            with mock.patch.object(inner.subprocess,"Popen",side_effect=popen):result=inner.observe(request,cgroup_root=cg)
            self.assertEqual(result["status"],"failed")
            self.assertEqual(result["cgroup_event_delta"]["oom_kill"],1)

    def test_signal_failure_not_hidden_by_gnu_time_exit_zero(self):
        with tempfile.TemporaryDirectory() as directory, mock.patch.dict(os.environ):
            path=Path(directory);request=self.request(path);cg=path/"cg";cgroup_files(cg)
            def popen(command,**kwargs):
                Path(command[command.index("-o")+1]).write_text(gnu_time(signal=9))
                return types.SimpleNamespace(pid=123,wait=lambda **kw:137)
            with mock.patch.object(inner.subprocess,"Popen",side_effect=popen):result=inner.observe(request,cgroup_root=cg)
            self.assertEqual(result["status"],"failed")
            self.assertEqual(result["terminated_by_signal"],9)


class AdapterTests(unittest.TestCase):
    def mock_launch(self, root, *, docker_exit=0, observer_limit=adapter.MEMORY_LIMIT_BYTES, docker_state=None, tool="candidate"):
        case=root/"runs/case"
        job={"tool":tool,"phase":"measured","replicate":1}
        request={"image_id":"sha256:"+"b"*64,"source_tree_sha256":"a"*64,
                 "configuration_sha256":"c"*64,"command":["mock-assembler"],
                 "memory_limit_bytes":adapter.MEMORY_LIMIT_BYTES,"cpu_cap":8}
        plan={"root":str(root),"repo":str(root),"input_signature":"a"*64,
              "environment_signature":"e"*64,"environment":{"image_id":request["image_id"]},
              "binary_identities":{tool:{"binary_sha256":"d"*64}}}
        observed={**request,"status":"ok","returncode":0,"gnu_time_exit_status":0,
                  "terminated_by_signal":None,"timed_out":False,"seconds":1.25,
                  "peak_rss_bytes":1048576,"peak_cgroup_memory_bytes":90000000,"peak_work_bytes":99,
                  "primary_memory_metric":inner.PRIMARY_MEMORY_METRIC,
                  "cgroup_event_delta":{"oom":0,"oom_kill":0},
                  "cgroup_after":{"memory_max_bytes":observer_limit,"memory_swap_max_bytes":0,"cpu_cap":8}}
        def fake_docker(command,stdout,stderr):
            stdout.write("HOST Docker RSS 999999999999\nMaximum resident set size (kbytes): 999999999\n")
            (case/"work/assembly.fa").write_text(">transcript\nACGT\n")
            (case/"inner-result.json").write_text(json.dumps(observed))
            return types.SimpleNamespace(returncode=docker_exit)
        spec={"command":["mock-assembler"],"assembly_candidates":[str(case/"work/assembly.fa")]}
        with mock.patch.object(adapter,"make_request",return_value=request),mock.patch.object(adapter,"job_spec",return_value=spec):
            if docker_state is None:
                record=adapter.launch(plan,job,case,run_command=fake_docker)
            else:
                def docker_api(command,**kwargs):
                    if command[:2]==["docker","run"]:return fake_docker(command,**kwargs)
                    self.assertEqual(command[:3],["docker","rm","-f"])
                    return types.SimpleNamespace(returncode=0)
                with mock.patch.object(adapter.subprocess,"run",side_effect=docker_api),mock.patch.object(adapter.subprocess,"check_output",return_value=json.dumps(docker_state)):
                    record=adapter.launch(plan,job,case)
        return record,plan,job,case

    def test_host_docker_output_is_not_used_as_assembler_rss(self):
        with tempfile.TemporaryDirectory() as directory:
            record,plan,job,case=self.mock_launch(Path(directory))
            self.assertEqual(record["status"],"ok")
            self.assertEqual(record["peak_rss_bytes"],1048576)
            self.assertEqual(record["peak_cgroup_memory_bytes"],90000000)
            self.assertFalse(record["host_docker_rss_used"])
            with self.assertRaises(FileExistsError):adapter.launch(plan,job,case,run_command=mock.Mock())

    def test_external_output_parent_exists_before_wrapper_launch(self):
        for tool in ["rnaspades","translig"]:
            with tempfile.TemporaryDirectory() as directory:
                record,plan,job,case=self.mock_launch(Path(directory),tool=tool)
                self.assertEqual(record["status"],"ok")
                self.assertTrue((case/"work"/tool).is_dir())

    def test_docker_failure_or_wrong_limit_never_becomes_completed_run(self):
        for docker_exit,limit in [(137,adapter.MEMORY_LIMIT_BYTES),(0,123)]:
            with tempfile.TemporaryDirectory() as directory:
                record,*_=self.mock_launch(Path(directory),docker_exit=docker_exit,observer_limit=limit)
                self.assertEqual(record["status"],"failed")
                self.assertNotIn("peak_rss_bytes",record)

    def test_daemon_oom_state_blocks_success_and_owned_container_is_removed(self):
        with tempfile.TemporaryDirectory() as directory:
            record,*_=self.mock_launch(Path(directory),docker_state={"Running":False,"OOMKilled":True,"ExitCode":0})
            self.assertEqual(record["status"],"failed")
            self.assertTrue(record["docker_state"]["OOMKilled"])
            self.assertTrue(record["owned_container_removed"])
            self.assertFalse(record["resource_observation_complete"])
            self.assertNotIn("peak_rss_bytes",record)

    def test_quality_inputs_required_before_first_run(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            plan={"root":str(root),"quality":None,"run_mode":"benchmark"}
            args=argparse.Namespace(plan=root/"plan.json",exclusive_cpu_slot=True,evaluate=True,mechanism_only=False)
            with mock.patch.object(adapter,"validate_plan",return_value=plan),mock.patch.object(adapter,"launch") as launch:
                with self.assertRaises(ValueError):adapter.execute(args)
            launch.assert_not_called()
            self.assertFalse((root/"execution.json").exists())

    def test_mechanism_scope_cannot_silently_become_comparable_repeats(self):
        tools,repetitions,warmups=adapter.run_profile("mechanism","rnaspades","candidate",None,None)
        self.assertEqual((tools,repetitions,warmups),(["rnaspades"],0,1))
        for selected,repetitions,warmups in [("rnaspades,trinity",0,1),("candidate",0,1),("rnaspades",3,1),("rnaspades",0,2)]:
            with self.assertRaises(ValueError):adapter.run_profile("mechanism",selected,"candidate",repetitions,warmups)
        with self.assertRaises(ValueError):adapter.run_profile("benchmark","rnaspades","candidate",3,1)
        with self.assertRaises(ValueError):adapter.run_profile("benchmark","","candidate",2,1)

    def test_mechanism_retains_quality_assembly_without_benchmark_medians(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);(root/"metrics").mkdir();(root/"assemblies").mkdir()
            assembly=root/"rna.fa";assembly.write_text(">rna\nACGT\n")
            records=[{"tool":"rnaspades","phase":"warmup","replicate":1,"status":"ok",
                      "directory":str(root),"assembly":str(assembly),"seconds":4,"peak_rss_bytes":1024,
                      "peak_cgroup_memory_bytes":5000}]
            summary=adapter.publish_mechanism({"root":str(root)},records)
            self.assertEqual(summary["status"],"ok")
            self.assertEqual((root/"assemblies/rnaspades.fa").read_text(),assembly.read_text())
            self.assertFalse(summary["resource_medians_published"])
            self.assertFalse((root/"metrics/resource_runs.tsv").exists())
            self.assertFalse((root/"metrics/assembler_resources.tsv").exists())

    def test_quality_requires_complete_tool_rows_and_native_signature(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);(root/"metrics").mkdir()
            inputs={"native":True};signature=adapter.canonical_sha(inputs)
            inner.write_json(root/"metrics/evaluation_inputs.json",{"inputs":inputs,"evaluation_signature":signature})
            plan={"root":str(root),"tools":["rnaspades","candidate"],
                  "quality":{"expected_evaluation_signature":signature}}
            rows=[{"tool":"rnaspades","evaluation_signature":signature}]
            fields=["tool","evaluation_signature"]
            adapter.write_tsv(root/"metrics/assembly_quality.tsv",rows,fields)
            with self.assertRaises(ValueError):adapter.completed_quality_signature(plan)
            rows.append({"tool":"candidate","evaluation_signature":signature})
            adapter.write_tsv(root/"metrics/assembly_quality.tsv",rows,fields)
            self.assertEqual(adapter.completed_quality_signature(plan),signature)
            plan["quality"]["expected_evaluation_signature"]="f"*64
            with self.assertRaises(ValueError):adapter.completed_quality_signature(plan)

    def test_external_builder_contract_and_translig_length_flag(self):
        repo=Path(__file__).resolve().parents[1]
        specs=adapter.external_specs(repo,Path("/reads1.gz"),Path("/reads2.gz"),Path("/outputs"))
        by_tool={s.name:s.command for s in specs}
        self.assertEqual(by_tool["rnaspades"],["/opt/bench/bin/rnaspades.py","-1","/reads1.gz","-2","/reads2.gz","-t","8","-m","6","-o","/outputs/rnaspades/run"])
        self.assertIn("-revcomp-right",by_tool["rnabloom"])
        self.assertEqual(by_tool["trinity"][by_tool["trinity"].index("--max_memory")+1],"6G")
        self.assertEqual(by_tool["translig"][by_tool["translig"].index("-t")+1],"200")

    def test_candidate_template_requires_v2_same_input_and_off_modes(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/"command.json"
            argv=["/usr/bin/time","-l","/host/mintx","assemble","--engine","v2","--left","/left","--right","/right","--v2-threads","8","--revcomp-right","--output","/old/out.fa","--report","/old/report.tsv","--work-dir","/old/tmp"]
            path.write_text(json.dumps(argv))
            spec=adapter.candidate_spec(path,Path("/left"),Path("/right"),Path("/new/work"))
            self.assertEqual(spec["command"][0],"/opt/mintx/bin/mintx")
            self.assertEqual(spec["assembly_candidates"],["/new/work/assembly.fa"])
            with self.assertRaises(ValueError):adapter.candidate_spec(path,Path("/wrong"),Path("/right"),Path("/new"))
            path.write_text(json.dumps(argv+["--v2-fragment-validation","/v5/audit.tsv"]))
            with self.assertRaises(ValueError):adapter.candidate_spec(path,Path("/left"),Path("/right"),Path("/new"))

    def test_fixed_native_container_protects_repo_and_separates_memory_cap_from_vm(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/"request.json";path.write_text("{}")
            plan={"repo":"/repo","root":"/repo/work/new","environment":{"image_id":"sha256:"+"a"*64}}
            command=adapter.docker_command(plan,path,"unique")
            self.assertIn("type=bind,src=/repo,dst=/repo,readonly",command)
            self.assertIn("type=bind,src=/repo/work/new,dst=/repo/work/new",command)
            self.assertEqual(command[command.index("--memory")+1],"7g")
            self.assertEqual(command[command.index("--memory-swap")+1],"7g")
            self.assertEqual(command[command.index("--cpus")+1],"8")
            self.assertIn("sha256:"+"a"*64,command)
            self.assertNotIn("-l",command)

    def test_balanced_schedule_unique_and_warmups_excluded_from_measured_count(self):
        jobs=adapter.schedule(["a","b","c","d","e"],3,1,20261002)
        self.assertEqual(jobs,adapter.schedule(["a","b","c","d","e"],3,1,20261002))
        self.assertEqual(len({(j["tool"],j["phase"],j["replicate"]) for j in jobs}),20)
        self.assertEqual(sum(j["phase"]=="measured" for j in jobs),15)

    def test_repeat_assembly_divergence_blocks_median_summary(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);(root/"metrics").mkdir();(root/"assemblies").mkdir()
            plan={"root":str(root),"tools":["candidate"],"configuration":{"repetitions":3},
                  "environment_signature":"e"*64,"input_signature":"a"*64,"configuration_sha256":"c"*64,
                  "binary_identities":{"candidate":{"binary_sha256":"b"*64}},"tool_versions":{"candidate":"v3"}}
            records=[]
            for replicate in range(1,4):
                assembly=root/f"rep{replicate}.fa";assembly.write_text(">a\nACGT\n")
                records.append({"tool":"candidate","phase":"measured","replicate":replicate,"status":"ok",
                                "directory":str(root),"seconds":replicate,"peak_rss_bytes":replicate*1024,
                                "peak_cgroup_memory_bytes":9_000_000,"peak_work_bytes":10,
                                "assembly":str(assembly),"assembly_sha256":"a"*64 if replicate<3 else "d"*64,
                                "command":["mintx","assemble","--engine","v2"]})
            result=adapter.publish_resources(plan,records)
            self.assertEqual(result["assembly_divergence_tools"],["candidate"])
            with (root/"metrics/assembler_resources.tsv").open() as handle:row=next(csv.DictReader(handle,delimiter="\t"))
            self.assertEqual(row["status"],"failed")
            self.assertEqual(row["seconds"],"")
            self.assertFalse((root/"assemblies/candidate.fa").exists())

    def test_completed_medians_use_rss_and_exclude_warmups(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);(root/"metrics").mkdir();(root/"assemblies").mkdir()
            plan={"root":str(root),"tools":["candidate"],"configuration":{"repetitions":3},
                  "environment_signature":"e"*64,"input_signature":"a"*64,"configuration_sha256":"c"*64,
                  "binary_identities":{"candidate":{"binary_sha256":"b"*64}},"tool_versions":{"candidate":"v3"}}
            assembly=root/"out.fa";assembly.write_text(">a\nACGT\n")
            base={"tool":"candidate","status":"ok","directory":str(root),"peak_cgroup_memory_bytes":9_000_000,
                  "peak_work_bytes":10,"assembly":str(assembly),"assembly_sha256":inner.sha256_file(assembly),
                  "command":["mintx","assemble","--engine","v2"]}
            rows=[dict(base,phase="measured",replicate=n,seconds=s,peak_rss_bytes=s*1024) for n,s in enumerate([1,3,2],1)]
            rows.append(dict(base,phase="warmup",replicate=1,seconds=999,peak_rss_bytes=999999999))
            result=adapter.publish_resources(plan,rows)
            self.assertEqual(result["status"],"ok")
            with (root/"metrics/assembler_resources.tsv").open() as handle:r=next(csv.DictReader(handle,delimiter="\t"))
            self.assertEqual(float(r["seconds"]),2)
            self.assertEqual(int(r["peak_rss_bytes"]),2048)
            with (root/"metrics/resource_runs.tsv").open() as handle:measured=list(csv.DictReader(handle,delimiter="\t"))
            self.assertEqual(len(measured),3)
            self.assertEqual(float(measured[0]["peak_ram_gib"]),1024/2**30)


if __name__=="__main__":
    unittest.main()
