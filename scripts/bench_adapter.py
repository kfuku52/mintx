"""Time just the pure adapter scanner from two versions of sample_reads.rs."""
from pathlib import Path
from statistics import median
import subprocess
import sys
import tempfile

from bench_sample import fixture

DRIVER = r"""
fn main() {
    let mut reads = Vec::new();
    for name in ["run0.fq", "run1.fq"] {
        let s = std::fs::read_to_string(name).unwrap();
        reads.extend(s.lines().skip(1).step_by(4).map(|s| s.as_bytes().to_vec()));
    }
    let mut calls = vec![0u32; reads.len()];
    let start = std::time::Instant::now();
    for _ in 0..6 {
        for (x, seq) in calls.iter_mut().zip(&reads) {
            *x = adapter(std::hint::black_box(seq)).map_or(0, |i| i as u32 + 1);
        }
        std::hint::black_box(&calls);
    }
    eprintln!("{}", start.elapsed().as_secs_f64());
    use std::io::Write;
    std::io::stdout().lock().write_all(&calls.iter().flat_map(|n| n.to_le_bytes()).collect::<Vec<_>>()).unwrap();
}
"""


def main():
    if len(sys.argv) != 3:
        sys.exit("expected baseline and candidate sample_reads.rs paths")
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        fixture(root, 60000)
        for i, source in enumerate(sys.argv[1:]):
            s = Path(source).read_text()
            probe = root / f"scanner{i}.rs"
            scanner = s[s.index("const ADAPTER"):s.index("fn poly_g")]
            probe.write_text(scanner.replace("pub(super) ", "") + DRIVER)
            subprocess.run(["rustc", "--edition=2021", "-O", probe, "--out-dir", root],
                           check=True)
        times = [[], []]
        expected = None
        for n in range(8):
            for i in ([1, 0] if n % 2 else [0, 1]):
                trial = subprocess.run([root / f"scanner{i}"], cwd=root, check=True,
                                       capture_output=True)
                if expected is None:
                    expected = trial.stdout
                if trial.stdout != expected:
                    raise ValueError("adapter calls differ")
                if n:
                    times[i].append(float(trial.stderr))
        for name, values in zip(sys.argv[1:], times):
            print(name, *values, "median", median(values))


if __name__ == "__main__":
    main()
