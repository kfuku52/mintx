"""Check the closed source allowlist and substitutions without invoking a build."""

from contextlib import contextmanager
from functools import partial
import hashlib
import json
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

if __package__:
    from . import diversity_ablation as ablation, diversity_runtime as runtime
else:
    import diversity_ablation as ablation
    import diversity_runtime as runtime


# Independent expectations. A future, unpinned checkout must exercise the
# refusal path, while the small fixture always exercises positive builds.
ATTESTED = {
    "cb6b35daed8e1e871fcf5609477dd01dfa3380e9d8e8c33ca989780d4fe1fb77",
    "6a8bd3064edcc904853c7d5c8845540a2e8daa389aca5c662e499469888a3002",
    "3e998f9b724e969297845d960ebfba081f38fd16e3edd853bcf3869bb2435e4b",
    "cfcc403c2b48a2e16751dca1b29f62ca2e2c63430b35e8a800d0b230955975ce",
    "0c97a621e2220782f9d252ee9a96743da2af9c7ca6a7c156018c7d028d23adad",
}
FIXTURE = "de78fc442f50042950da66a5a726991cec823419fa883e0e93e22163084c9bac"


@contextmanager
def pinned_fixture():
    with TemporaryDirectory() as directory:
        root = Path(directory)
        files = {"Cargo.toml": "[workspace]\n", "Cargo.lock": "version = 4\n",
                 "src/main.rs": "fn main() {}\n", "crates/example/src/lib.rs": "// fixture\n",
                 ablation.POLICY: ablation.ORIGINAL + "    fn enough() {}\n}\n"}
        for name, content in files.items():
            (root/name).parent.mkdir(parents=True, exist_ok=True)
            (root/name).write_text(content)
        with patch.dict(os.environ, HOME=directory), patch.object(ablation, "ROOT", root), \
                patch.object(ablation, "TRUSTED", frozenset({FIXTURE})):
            yield root


class Ablation(unittest.TestCase):
    def test_only_policy_changed(self):
        fixture = "prefix\n" + ablation.ORIGINAL + "    fn enough() {}\n}\nsuffix\n"
        for name, starts, error in [("A", 3, "raw.error.unwrap_or(0.)"),
                                    ("B", 2, "raw.error.unwrap_or(0.)"), ("C", 3, "0.")]:
            text = ablation.transform(fixture, name)
            self.assertTrue(text.startswith("prefix\nimpl Policy {\n    pub fn from_raw("))
            self.assertTrue(text.endswith("    fn enough() {}\n}\nsuffix\n"))
            self.assertIn(f"starts: {starts},\n            error: {error},", text)
            self.assertNotIn("let replicated", text)
            with self.assertRaises(ValueError):
                ablation.transform(text, name)

    def test_missing_drift_and_duplicate(self):
        original = ablation.ORIGINAL
        for fixture in ("", original.replace("512", "1024"), original * 2):
            with self.assertRaisesRegex(ValueError, "unexpected"):
                ablation.transform(fixture, "A")

    def test_whole_tree_is_pinned(self):
        self.assertEqual(ablation.TRUSTED, ATTESTED)
        hashes = ablation.inventory(ablation.ROOT)
        snapshot = hashlib.sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest()
        if snapshot in ATTESTED:
            self.assertEqual(ablation.verify(hashes), snapshot)
            source = (ablation.ROOT / ablation.POLICY).read_text()
            for key in ablation.CONTROLS:
                self.assertNotEqual(source, ablation.transform(source, key))
            self.check_isolated_build(snapshot)
        else:
            self.check_refusal(ablation.ROOT)
        for changed in (hashes | {"Cargo.toml": "different"}, hashes | {"src/new.rs": "0"}):
            with self.assertRaisesRegex(ValueError, "unexpected source"):
                ablation.verify(changed)

    def test_symlink_refusal(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            for path in ("Cargo.toml", "Cargo.lock"):
                (root / path).touch()
            (root / "src").mkdir()
            (root / "crates").mkdir()
            (root / "src/file.rs").symlink_to(root / "Cargo.lock")
            with self.assertRaisesRegex(ValueError, "link"):
                ablation.inventory(root)

    def test_isolated_build_contract_without_compiling(self):
        with pinned_fixture():
            self.check_isolated_build(FIXTURE)

    def check_isolated_build(self, snapshot):
        original = ablation.inventory(ablation.ROOT)
        source = (ablation.ROOT / ablation.POLICY).read_text()
        scratch = []

        def inspect(command, *, cwd, env, check):
            self.assertTrue(check)
            self.assertEqual(command, ["cargo", "build", "--locked", "--offline", "--release", "-j", "4"])
            self.assertNotIn("RUSTFLAGS", env)
            self.assertNotIn("RUSTC_WRAPPER", env)
            self.assertEqual(set(env), {"PATH", "HOME", "CARGO_HOME", "TMPDIR", "CARGO_TARGET_DIR"})
            self.assertEqual(env["PATH"], os.environ.get("PATH", os.defpath))
            work = Path(env["TMPDIR"])
            home = Path(env["HOME"])
            cargo = Path(env["CARGO_HOME"])
            self.assertEqual(home.parent, work)
            self.assertEqual(cargo, home / ".cargo")
            self.assertFalse((cargo / "config.toml").exists())
            self.assertFalse((cargo / "config").exists())
            for name in ("index", "cache"):
                self.assertEqual((cargo / "registry" / name / "fixture").read_text(), name)
            self.assertFalse((cargo / "registry/src").exists())
            self.assertNotIn(work, scratch)
            scratch.append(work)
            self.assertEqual(cwd.parent, work)
            self.assertEqual({p.name for p in cwd.iterdir()}, {"Cargo.toml", "Cargo.lock", "src", "crates"})
            key = "ABC"[len(scratch)-1]
            self.assertEqual((cwd/ablation.POLICY).read_text(), ablation.transform(source, key))
            copy = ablation.inventory(cwd)
            self.assertEqual(original.keys(), copy.keys())
            self.assertEqual([p for p in original if original[p] != copy[p]], [ablation.POLICY])
            target = Path(env["CARGO_TARGET_DIR"])
            self.assertEqual(target.parent, work)
            self.assertFalse(target.exists())
            (target/"release").mkdir(parents=True)
            (target/"release/mintx").write_text(f"fixture {key}")

        with TemporaryDirectory() as directory, \
                patch.dict(os.environ, HOME=directory, CARGO_HOME=directory + "/.cargo",
                           RUSTFLAGS="ignored", RUSTC_WRAPPER="ignored"), \
                patch.object(ablation.subprocess, "run", side_effect=inspect) as build:
            cargo = Path(directory) / ".cargo"
            for name in ("index", "cache", "src"):
                path = cargo / "registry" / name
                path.mkdir(parents=True)
                (path / "fixture").write_text(name)
            (cargo / "config.toml").write_text('[build]\nrustflags = ["--cfg", "fixture_home"]\n')
            output = Path(directory)/"controls"
            ablation.build(output)
            self.assertEqual(build.call_count, 3)
            self.assertTrue(all(not p.exists() for p in scratch))
            self.assertEqual(ablation.inventory(ablation.ROOT), original)
            manifest = json.loads((output/"manifest.json").read_text())
            self.assertEqual(manifest["inputs"], original)
            self.assertEqual(manifest["snapshot"], snapshot)
            self.assertEqual(manifest["command"], ablation.BUILD)
            for key in "ABC":
                variant = output/f"mintx-{key}"
                self.assertEqual(variant.read_text(), f"fixture {key}")
                self.assertEqual(manifest["controls"][key]["binary_sha256"], ablation.digest(variant))
            with self.assertRaises(FileExistsError):
                ablation.build(output)
            self.assertEqual(build.call_count, 3)

    def test_ancestor_cargo_config_rejected_before_build(self):
        with pinned_fixture(), TemporaryDirectory() as directory, \
                patch.object(ablation.subprocess, "run") as build:
            root = Path(directory)
            for name in ("config.toml", "config"):
                ancestor = root / name
                scratch = ancestor / "nested" / "tmp"
                scratch.mkdir(parents=True)
                settings = ancestor / ".cargo" / name
                settings.parent.mkdir()
                contents = '[build]\nrustflags = ["--cfg", "fixture_ancestor"]\n'
                settings.write_text(contents)
                with self.subTest(name=name), patch.object(ablation, "TemporaryDirectory",
                        partial(TemporaryDirectory, dir=scratch)), self.assertRaisesRegex(
                            ValueError, "Cargo config"):
                    ablation.build(ancestor / "controls")
                build.assert_not_called()
                self.assertEqual(settings.read_text(), contents)
                self.assertEqual(list(scratch.iterdir()), [])

    def test_untrusted_tree_fails_before_any_build_or_output(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            (root/"src/phase").mkdir(parents=True)
            (root/"crates").mkdir()
            (root/ablation.POLICY).write_text(ablation.ORIGINAL)
            (root/"Cargo.toml").write_text("unexpected")
            (root/"Cargo.lock").touch()
            self.check_refusal(root)

    def check_refusal(self, root):
        with TemporaryDirectory() as directory, patch.object(ablation, "ROOT", root), \
                patch.object(ablation.subprocess, "run") as build:
            output = Path(directory)/"controls"
            with self.assertRaisesRegex(ValueError, "unexpected source"):
                ablation.build(output)
            build.assert_not_called()
            self.assertFalse(output.exists())

    def test_fixture_drift_before_build(self):
        for name in ("Cargo.toml", "Cargo.lock", "src/main.rs", ablation.POLICY,
                     "src/new.rs", "crates/example/src/lib.rs"):
            with self.subTest(name=name), pinned_fixture() as root:
                with (root/name).open("a") as stream:
                    stream.write("unexpected\n")
                self.check_refusal(root)

    def test_drift_in_private_copy_prevents_build(self):
        copyfile = ablation.shutil.copyfile

        def change(src, dst):
            copyfile(src, dst)
            if src.name == "main.rs":
                dst.write_text("changed")

        with pinned_fixture() as root, patch.object(ablation.subprocess, "run") as build, \
                patch.object(ablation.shutil, "copyfile", side_effect=change):
            with self.assertRaisesRegex(ValueError, "unexpected source"):
                ablation.build(root/"controls")
            build.assert_not_called()

    def test_copy_and_source_checked_after_build(self):
        def change(command, *, cwd, env, check):
            target = Path(env["CARGO_TARGET_DIR"])/"release"
            target.mkdir(parents=True)
            (target/"mintx").write_text("fixture")
            if copy or build.call_count == 3:
                ((cwd if copy else root)/"src/main.rs").write_text("changed")

        for copy in (True, False):
            with self.subTest(copy=copy), pinned_fixture() as root, \
                    patch.object(ablation.subprocess, "run", side_effect=change) as build:
                with self.assertRaisesRegex(ValueError, "unexpected"):
                    ablation.build(root/"controls")
                self.assertEqual(build.call_count, 1 if copy else 3)
                self.assertFalse((root/"controls/manifest.json").exists())

    def test_subprocess_paths(self):
        for path in ("trusted/bin:/bin", None):
            with self.subTest(path=path), TemporaryDirectory() as directory, \
                    patch.dict(os.environ, HOME=directory):
                if path is None:
                    os.environ.pop("PATH", None)
                else:
                    os.environ["PATH"] = path
                root = Path(directory)
                env = ablation.build_environment(root/"copy", root/"target")
                self.assertEqual(env["PATH"], path or os.defpath)
                cmd = [sys.executable, "-BS", "-c", "import os, sys; sys.stderr.write(os.environ['PATH'])"]
                self.assertEqual(runtime.measure(cmd, root)[0], path or os.defpath)


if __name__ == "__main__":
    unittest.main()
