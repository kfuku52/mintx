#!/bin/bash
# Run from scheduler-local scratch only, after checking the source package.
set -euo pipefail
assets=$1
cache=$2
rsync -L --bwlimit=20480 "$cache"/{inputs.tgz,toolchain.sha,locked.tsv} \
    "$assets"/{cargo,rust-std,rustc}-1.94.0-x86_64-unknown-linux-gnu.tar.xz "$assets/mintx.tar.gz" .
sha256sum -c - <<'SUM'
3463096cf9fd1c788f824d293a03d7db2085df9176d5ff61ec091e733a704e49  inputs.tgz
5c5a465630b4a34e5f9e81bc99fd8655c1341015f88dc1e842ddb9223a51f735  locked.tsv
f0003b587e77096886db5b340f25155b7d7039e7c12ecf511be1d9d8d40b61b1  toolchain.sha
8a8972fc6902a2655d3e958ebf263d339a93d362a4c96b6adf130189f04dd4ce  mintx.tar.gz
SUM
sha256sum -c toolchain.sha
tar --no-anchored -xzf inputs.tgz extra
tar --warning=no-unknown-keyword -xzf mintx.tar.gz mintx/vendor
mkdir vendor
"${NODE_PYTHON:?}" -BS - <<'PY'
import hashlib, json, tomllib
from pathlib import Path
packages = tomllib.loads(Path("project/Cargo.lock").read_text())["package"]
locked = {p["name"]+"-"+p["version"]: (p["name"],p["checksum"]) for p in packages if "source" in p}
count = 0
for line in Path("locked.tsv").read_text().splitlines():
    name,key,h,origin = line.split("\t")
    if locked.pop(key) != (name,h):
        raise ValueError(key)
    root = Path("mintx/vendor")/name if origin=="cached" else Path("extra")/key
    data = json.loads((root/".cargo-checksum.json").read_bytes())
    if root.is_symlink() or data["package"] != h or not data["files"]:
        raise ValueError(key)
    for rel, expected in data["files"].items():
        p = root/rel
        if p.is_symlink() or not p.resolve().is_relative_to(root.resolve()) or hashlib.sha256(p.read_bytes()).hexdigest()!=expected:
            raise ValueError(key)
        count += 1
    root.rename(Path("vendor")/key)
if locked or count != 4330:
    raise ValueError("incomplete vendor tree")
print("verified vendor files", count)
PY
for component in rustc rust-std cargo; do
    name="$component-1.94.0-x86_64-unknown-linux-gnu"
    tar xf "$name.tar.xz"
    "$name/install.sh" --disable-ldconfig --prefix="$PWD/rust"
done
export PATH="$PWD/rust/bin:$PATH" CARGO_HOME="$PWD/cargo" CARGO_INCREMENTAL=0 CARGO_NET_OFFLINE=true
export CARGO_TARGET_DIR="$PWD/target" RUST_TEST_THREADS=1
unset RUSTFLAGS CARGO_ENCODED_RUSTFLAGS RUSTC_WRAPPER RUSTC
rustc -Vv
cargo -V
[[ $(rustc -V) = 'rustc 1.94.0 '* && $(cargo -V) = 'cargo 1.94.0 '* ]]
vendor=$PWD/vendor
cd project
offline_cargo() {
    cargo --config 'source.crates-io.replace-with="vendored-sources"' \
        --config "source.vendored-sources.directory=\"$vendor\"" "$@" --locked --offline -j4
}
sha256sum -c --quiet files.sha
offline_cargo build --release --bin mintx
offline_cargo test --workspace --all-targets
offline_cargo test --workspace --doc
sha256sum -c --quiet files.sha
"$CARGO_TARGET_DIR/release/mintx" --version
cp "$CARGO_TARGET_DIR/release/mintx" ../bench/result/mintx
