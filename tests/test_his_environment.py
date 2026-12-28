"""离线验证 HIS 补装计划和发布。替换 pip、Git、编译和下载，不安装任何真实依赖。"""

import fcntl
import hashlib
import io
import os
import sys
import tempfile
import unittest
from contextlib import ExitStack, redirect_stdout
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from environment import his_environment as his
from environment import prepare_environment as entry


class HisSetupTests(unittest.TestCase):
    def setUp(self):
        stack = ExitStack()
        self.addCleanup(stack.close)
        self.base = Path(stack.enter_context(tempfile.TemporaryDirectory()))
        self.tools = self.base / "personal dir/share/fep-vhh/amber26-py312"
        amber = self.base / "shared Amber"
        amber.mkdir()
        stack.enter_context(
            patch.dict(
                os.environ,
                {
                    "PATH": os.defpath,
                    "FEP_SERVER": "custom",
                    "AMBERHOME": str(amber),
                    "FEP_CONDA_PREFIX": sys.prefix,
                    "FEP_PYTHON": sys.executable,
                    "FEP_USER_TOOLS": str(self.tools),
                    "FEP_CPU_JOBS": "12",
                    "PROPKA": str(amber / "propka3"),
                    "REDUCE": str(amber / "reduce"),
                    "REDUCE_HET_DICT": "",
                },
                clear=True,
            )
        )
        self.dictionary = b"test dictionary"
        self.output = stack.enter_context(redirect_stdout(io.StringIO()))
        stack.enter_context(
            patch.object(his, "DICT_SHA256", hashlib.sha256(self.dictionary).hexdigest())
        )
        self.preflight = stack.enter_context(patch.object(his, "require_build_tools"))
        self.download = stack.enter_context(
            patch.object(his, "urlopen", return_value=io.BytesIO(self.dictionary))
        )
        self.command = stack.enter_context(
            patch.object(his, "install_command", side_effect=self.fake_command)
        )
        self.gemmi = stack.enter_context(
            patch.object(
                his,
                "import_module",
                return_value=SimpleNamespace(__file__="test-gemmi", __version__="0.7.5"),
            )
        )

    @staticmethod
    def stub(path, script):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("#!/bin/sh\n" + script + "\n")
        path.chmod(0o700)

    def fake_command(self, args, cwd):
        self.assertTrue(cwd.is_relative_to(self.tools))
        if args[0] == "git":
            if args[1] in ("fetch", "checkout"):
                self.assertEqual(args[-1], his.REDUCE_COMMIT)
            return
        if args[0] == "make":
            self.assertEqual(args, ["make", "-j", "4"])
            self.stub(cwd / "reduce_src/reduce", "echo reduce.4.17.261012 >&2\nexit 2")
            (cwd / his.DICTIONARY).write_bytes(self.dictionary)
            return
        self.assertEqual(args[0], sys.executable)
        self.assertIn("--no-deps", args)
        self.assertIn("--only-binary=:all:", args)
        self.assertNotIn("--upgrade", args)
        dest = Path(args[args.index("--target") + 1])
        self.assertTrue(dest.is_relative_to(self.tools))
        name, version = args[-1].split("==")
        package = dest / name
        package.mkdir(parents=True)
        (package / "__init__.py").write_text(f"__version__ = {version!r}\n")
        if name == "propka":
            self.stub(dest / "bin/propka3", "echo propka3 3.5.1")

    def test_all_missing_preview_and_mocked_publish(self):
        self.gemmi.side_effect = ModuleNotFoundError("test", name="gemmi")
        self.assertEqual(entry.prepare_his(False), 0)
        self.assertFalse(self.tools.exists())
        self.preflight.assert_not_called()
        self.command.assert_not_called()
        self.download.assert_not_called()
        self.assertEqual(entry.prepare_his(True), 0)
        self.preflight.assert_called_once_with(["Gemmi", "PROPKA", "REDUCE"])
        self.assertEqual(
            sorted(p.name for p in self.tools.iterdir()), ["gemmi", "propka", "reduce-4.17"]
        )
        self.assertFalse(list((self.base / "shared Amber").iterdir()))
        self.download.assert_not_called()

    def test_only_missing_propka_and_repeated_check(self):
        self.stub(Path(os.environ["REDUCE"]), "echo reduce.4.17.261012 >&2\nexit 2")
        dictionary = self.base / "dictionary"
        dictionary.write_bytes(self.dictionary)
        os.environ["REDUCE_HET_DICT"] = str(dictionary)
        self.assertEqual(entry.prepare_his(True), 0)
        self.preflight.assert_called_once_with(["PROPKA"])
        self.assertEqual(self.command.call_count, 1)
        os.environ["PROPKA"] = str(self.tools / "propka/bin/propka3")
        self.assertEqual(entry.prepare_his(True), 0)
        self.assertIn("无需安装", self.output.getvalue())
        self.assertEqual(self.command.call_count, 1)
        self.download.assert_not_called()

    def test_missing_dictionary_only(self):
        self.stub(Path(os.environ["REDUCE"]), "echo reduce.4.17.261012 >&2\nexit 2")
        self.stub(Path(os.environ["PROPKA"]), "echo propka3 3.5.1")
        self.assertEqual(entry.prepare_his(True), 0)
        self.command.assert_not_called()
        self.download.assert_called_once()
        self.assertIn(his.REDUCE_COMMIT, self.download.call_args.args[0])
        self.assertEqual(
            (self.tools / "reduce-dict-4.17" / his.DICTIONARY).read_bytes(), self.dictionary
        )

    def test_version_conflict_and_explicit_bad_path_do_not_install(self):
        self.gemmi.return_value.__version__ = "0.6.0"
        self.assertEqual(entry.prepare_his(True), 1)
        self.gemmi.return_value.__version__ = "0.7.1"
        os.environ["FEP_HIS_OVERRIDES"] = " PROPKA"
        self.assertEqual(entry.prepare_his(True), 1)
        self.assertFalse(self.tools.exists())
        self.preflight.assert_not_called()
        self.command.assert_not_called()

    def test_partial_failure_keeps_existing_files(self):
        keep = self.tools / "gemmi/marker"
        keep.parent.mkdir(parents=True)
        keep.write_text("keep")
        with patch.object(his, "DICT_SHA256", "0" * 64), self.assertRaisesRegex(ValueError, "字典"):
            entry.prepare_his(True)
        self.assertEqual(keep.read_text(), "keep")
        self.assertEqual([p.name for p in self.tools.iterdir()], ["gemmi"])
        self.assertFalse(list((self.base / "shared Amber").iterdir()))

    def test_network_error_and_lock(self):
        self.tools.mkdir(parents=True)
        fd = os.open(self.tools, os.O_RDONLY | os.O_DIRECTORY)
        try:
            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
            with self.assertRaisesRegex(ValueError, "其他进程"):
                entry.prepare_his(True)
        finally:
            os.close(fd)
        self.command.assert_not_called()
        self.command.side_effect = OSError("offline")
        with self.assertRaisesRegex(OSError, "offline"):
            entry.prepare_his(True)
        self.assertFalse(list(self.tools.iterdir()))

    def test_incomplete_destination_is_never_overwritten(self):
        original = self.tools / "propka/marker"
        original.parent.mkdir(parents=True)
        original.write_text("keep")
        self.assertEqual(entry.prepare_his(True), 1)
        self.assertEqual(original.read_text(), "keep")
        self.preflight.assert_not_called()


if __name__ == "__main__":
    unittest.main()
