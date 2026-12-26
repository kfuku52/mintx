"""Additional warm pass. Run assembly immediately followed by query-indexed selection."""
from pathlib import Path
import sys

from v3_swissprot_study import (RUNS, STEM, SEARCH_FILES, panel, prior, require, save, search_trial,
                               selector, sha, timed, validate)


def pair(work, run, tools, first, expected):
    dest = work/run
    out = dest/"pair"
    out.mkdir()
    binary = work/"base-mintx"
    mates = prior.inputs(work, run)
    full, rep, mapping, conf, report, filtered, graph = (out/k for k in prior.OUTPUTS)
    # Defer digest checks until both stages finish to avoid warming the catalogs separately.
    assembly = timed([binary, *prior.OPTIONS, "--scratch-dir", out, "-1", mates[0], "-2", mates[1],
                      "-o", full, "--report", report, "--component-confidence", conf,
                      "--representatives", rep, "--representative-map", mapping,
                      "--filtered", filtered, "--gfa", graph])
    indexed = out/"indexed"
    times = search_trial(work, out, indexed, tools, True)
    outputs = {name: sha(out/name) for name in prior.OUTPUTS}
    stats = {k: v for k,v in prior.stats(out).items() if not k.endswith("_ms")}
    prior.repeat_check(first, dict(binary_sha256=sha(binary), input_sha256=sha(dest/"input.json"),
                                   stats=stats, outputs=outputs))
    files = {k: sha(indexed/k) for k in (*SEARCH_FILES, "indexed.fa", "indexed.json")}
    require(all(expected["indexed/"+k] == digest for k,digest in files.items()),
            "changed paired result")
    selector.check_cache(indexed, tools, selector.INDEXED)
    data = dict(assembly=assembly, outputs=outputs, times=times, indexed=files,
                wall_s=round(sum(t["seconds"] for t in times.values()), 6),
                cpu_s=round(sum(t["cpu_seconds"] for t in times.values()), 6),
                rss_bytes=max(t.get("rss_bytes", 0) for t in times.values()))
    save(out/"pair.json", data)
    print(run, assembly["seconds"], data["wall_s"], flush=True)
    return data


def main(work):
    meta = panel.verified(work)
    samples = {}
    for run in RUNS:
        assembly, trials = validate(work, run, meta)
        samples[run] = pair(work, run, meta["tools"], assembly["first"], trials["first"]["outputs"])
    require(meta == panel.verified(work), "changed tools")
    save(work/(STEM+"_pair.json"), dict(script_sha256=sha(Path(__file__)),
         study_sha256=sha(work/(STEM+".json")), samples=samples))


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(strict=True))
