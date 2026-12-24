"""Node-side handoff of a single completed result."""
import hashlib
import os
from pathlib import Path
import platform
import sys

from phase1_store import check, load, stage_result, put


def main():
    cpu = next(s.split(":", 1)[1].strip() for s in Path("/proc/cpuinfo").read_text().splitlines()
               if s.startswith("model name"))
    if sys.argv[1] == "cpu":
        check(hashlib.sha256(cpu.encode()).hexdigest() == sys.argv[2], "different CPU model")
        return
    stage, lock, unit, *mode = sys.argv[1:]
    stage = Path(stage)
    identity = dict(unit=unit, lock=lock, job=os.environ["JOB_ID"], run=stage.parent.name)
    if mode:
        ack = load(stage/(unit+".ack"))
        check(ack["meta"] == load(stage/(unit+".ready"))["meta"]
              and ack["meta"]["identity"] == identity and not os.path.lexists(stage/(unit+".zip")),
              "missing verified cleanup")
        return
    result = Path("bench/result")
    put(result/"environment.json", dict(cpu=cpu, system=platform.platform(),
                                       queue=os.environ["QUEUE"], slots=int(os.environ["NSLOTS"])))
    stage_result(result, stage, identity)


if __name__ == "__main__":
    main()
