"""Build three offline MinTx policy controls only from attested source snapshots."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

if __package__:
    from .diversity_io import digest, fresh, require
else:
    from diversity_io import digest, fresh, require


ROOT = Path(__file__).resolve().parents[1]
TRUSTED = frozenset({
    "cb6b35daed8e1e871fcf5609477dd01dfa3380e9d8e8c33ca989780d4fe1fb77",
    "6a8bd3064edcc904853c7d5c8845540a2e8daa389aca5c662e499469888a3002",
    "3e998f9b724e969297845d960ebfba081f38fd16e3edd853bcf3869bb2435e4b",
    "cfcc403c2b48a2e16751dca1b29f62ca2e2c63430b35e8a800d0b230955975ce",
    "0c97a621e2220782f9d252ee9a96743da2af9c7ca6a7c156018c7d028d23adad",
})
POLICY = "src/phase/evidence.rs"
BUILD = ["cargo", "build", "--locked", "--offline", "--release", "-j", "4"]
CONTROLS = {"A": (3, True), "B": (2, True), "C": (3, False)}
ORIGINAL = """impl Policy {
    pub fn from_raw(raw: &Signals) -> Self {
        // Only relax from three to two distinct starts for a well sampled,
        // replicated, low-noise spectrum. Never interpret absence as purity.
        let replicated = raw.replicated >= 12 && raw.replicated * 4 >= raw.biallelic * 3;
        let sampled = raw.unflagged_min >= 512 && raw.unflagged_min * 2 >= raw.fragments;
        let diverse = raw.pi.is_some_and(|pi| pi >= 0.0005);
        let clean = raw.error.is_some_and(|e| e <= 0.01);
        Self {
            starts: if sampled && replicated && diverse && clean {
                2
            } else {
                3
            },
            error: raw.error.unwrap_or(0.),
        }
    }
"""


def transform(source, control):
    require(source.count(ORIGINAL) == 1, "unexpected Policy::from_raw source")
    starts, guard = CONTROLS[control]
    error = "raw.error.unwrap_or(0.)" if guard else "0."
    arg = "raw" if guard else "_raw"
    replacement = f"""impl Policy {{
    pub fn from_raw({arg}: &Signals) -> Self {{
        Self {{
            starts: {starts},
            error: {error},
        }}
    }}
"""
    return source.replace(ORIGINAL, replacement, 1)


def inventory(root):
    files = [root / "Cargo.toml", root / "Cargo.lock"]
    for name in ("src", "crates"):
        folder = root / name
        require(folder.is_dir() and not folder.is_symlink(), f"unexpected {name} tree")
        for path in folder.rglob("*"):
            require(not path.is_symlink(), f"unexpected link {path}")
            if not path.is_dir():
                files.append(path)
    result = {}
    for path in sorted(files):
        require(path.is_file() and not path.is_symlink(), f"unexpected input {path}")
        result[str(path.relative_to(root))] = digest(path)
    return result


def verify(files):
    fingerprint = hashlib.sha256(json.dumps(files, sort_keys=True).encode()).hexdigest()
    require(fingerprint in TRUSTED, f"unexpected source tree {fingerprint}")
    return fingerprint


def build_environment(work, target):
    # Cargo also searches the working directory and its ancestors, even with
    # CARGO_HOME set. Reject both filenames, including symlinks, without reading them.
    for directory in (work, *work.parents):
        for name in ("config.toml", "config"):
            config = directory / ".cargo" / name
            try:
                config.lstat()
            except FileNotFoundError:
                continue
            raise ValueError(f"unexpected Cargo config: {config}")

    # Reuse only the offline index and crate archives. Cargo unpacks the locked
    # dependencies afresh, with no user configuration or cached source trees.
    home = work.parent / "home"
    cargo = home / ".cargo"
    registry = cargo / "registry"
    registry.mkdir(parents=True)
    for name in ("index", "cache"):
        (registry / name).symlink_to(Path.home() / ".cargo" / "registry" / name,
                                     target_is_directory=True)
    return dict(PATH=os.environ.get("PATH", os.defpath),
                HOME=str(home), CARGO_HOME=str(cargo), TMPDIR=str(work.parent),
                CARGO_TARGET_DIR=str(target))


def build(output):
    inputs = inventory(ROOT)
    snapshot = verify(inputs)
    source = (ROOT / POLICY).read_text()
    variants = {key: transform(source, key) for key in CONTROLS}
    output = fresh(output)
    manifest = dict(snapshot=snapshot, inputs=inputs, command=BUILD, controls={})
    for key, (starts, guard) in CONTROLS.items():
        with TemporaryDirectory(prefix="mintx-control-") as temp:
            work = Path(temp).resolve() / "copy"
            for name in inputs:
                (work / name).parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(ROOT / name, work / name)
            require(verify(inventory(work)) == snapshot, "source changed during copying")
            changed = work / POLICY
            require(source == changed.read_text(), "source changed during copying")
            changed.write_text(variants[key])
            expected = inputs | {POLICY: hashlib.sha256(variants[key].encode()).hexdigest()}
            require(inventory(work) == expected, "unexpected change before build")
            target = work.parent / "target"
            env = build_environment(work, target)
            subprocess.run(BUILD, cwd=work, env=env, check=True)
            require(inventory(work) == expected, "unexpected change during build")
            variant = output / f"mintx-{key}"
            with (target / "release/mintx").open("rb") as src, variant.open("xb") as dst:
                shutil.copyfileobj(src, dst)
            variant.chmod(0o700)
            manifest["controls"][key] = dict(starts=starts, global_error_guard=guard,
                                              source_sha256=expected[POLICY],
                                              binary_sha256=digest(variant))
    require(verify(inventory(ROOT)) == snapshot, "source changed during build")
    with (output / "manifest.json").open("x") as stream:
        json.dump(manifest, stream, indent=2)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--output", type=Path, required=True)
    build(parser.parse_args().output)
