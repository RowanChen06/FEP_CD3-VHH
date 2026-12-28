"""在临时项目验证 Pro 6000 默认值、换机和显卡筛选。模拟外部工具，不运行 Amber。"""

import io
import json
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from environment import prepare_environment as env


def profile():
    """仅读取仓库配置，避免测试机已经激活的 Amber 或 Conda 污染默认路径。"""
    result = subprocess.run(
        ["bash", "-c", 'source "$1" && env -0', "test", ROOT / "environment/server.env"],
        env={"PATH": os.environ["PATH"]},
        check=True,
        text=True,
        capture_output=True,
    )
    return dict(item.split("=", 1) for item in result.stdout.split("\0") if item)


def gpu_csv(n=8):
    return "".join(
        f"{i}, GPU-a{i}, {2048 if i == 1 else 0}, {75 if i == 2 else 0}, "
        "NVIDIA RTX PRO 6000 Blackwell Server Edition, 97887, 610.43.02, Enabled, Disabled, 12.0\n"
        for i in range(n)
    )


class ProfileTests(unittest.TestCase):
    def test_pro6000_defaults_and_host(self):
        config = profile()
        amber = "/data1/lxg/amber26/amber26"
        conda = "/data1/lxg/miniconda3/envs/amber26"
        self.assertEqual(config["FEP_SERVER"], "pro6000")
        self.assertEqual(config["FEP_GPU_IDS"], "auto")
        self.assertNotIn("CUDA_VISIBLE_DEVICES", config)
        self.assertEqual(config["AMBER_ENV"], amber + "/amber.sh")
        for key, program in (
            ("PMEMD", "pmemd.cuda"),
            ("TLEAP", "tleap"),
            ("CPPTRAJ", "cpptraj"),
            ("REDUCE", "reduce"),
        ):
            self.assertEqual(config[key], f"{amber}/bin/{program}")
        self.assertEqual(config["FEP_PYTHON"], conda + "/bin/python")
        self.assertEqual(config["FEP_MPIRUN"], conda + "/bin/mpirun")
        self.assertEqual(config["FEP_EXPECT_PYTHON"], "3.12.15")
        self.assertEqual(config["FEP_EXPECT_OPENMPI"], "5.0.8")
        self.assertEqual(config["FEP_CONDA_SH"], "/data1/lxg/miniconda3/etc/profile.d/conda.sh")
        self.assertEqual(config["FEP_CONDA_TARGET"], "amber26")
        self.assertEqual(config["FEP_EXPECT_CONDA_EXE"], "/data1/lxg/miniconda3/bin/conda")
        self.assertEqual(config["FEP_EXPECT_AMBER_ENTRIES"], "179")
        self.assertEqual(config["FEP_USER_TOOLS"], "/data1/cyx/share/fep-vhh/amber26-py312")
        self.assertEqual(config["FEP_PMEMD_BUILD"], "CUDA 12.8 / sm_120")
        cpu = {
            "Model name": "Intel(R) Xeon(R) Gold 6530",
            "Socket(s)": "2",
            "Core(s) per socket": "32",
            "CPU(s)": "128",
            "NUMA node(s)": "2",
            "L3 cache": "335544320 (2 instances)",
        }
        lscpu = json.dumps({"lscpu": [{"field": k + ":", "data": v} for k, v in cpu.items()]})
        files = {
            "/sys/class/dmi/id/product_name": "OEM 6U Rack Server ZH-6201-Pro6000",
            "/sys/class/dmi/id/board_name": "XE-Server Board",
            "/sys/class/dmi/id/bios_version": "V1.39",
            "/proc/meminfo": f"MemTotal: {1024 * 2**20} kB\nSwapTotal: {15 * 2**20} kB",
            "/proc/mounts": "/dev/nvme0n1 /data1 xfs rw\n/dev/nvme1n1 /data2 xfs rw",
            "/sys/class/net/bond4/operstate": "up",
        }
        with (
            patch.dict(os.environ, config, clear=True),
            patch.object(env, "read_line", side_effect=files.get),
            patch.object(env, "query", return_value=lscpu),
            patch.object(
                env.shutil, "disk_usage", return_value=SimpleNamespace(total=3.5 * 2**40, free=2**40)
            ),
            patch.object(
                env.platform,
                "freedesktop_os_release",
                return_value={"PRETTY_NAME": "Ubuntu 24.04.3 LTS"},
            ),
            patch.object(env.platform, "release", return_value="6.8.0-155-generic"),
            patch.object(env.platform, "machine", return_value="x86_64"),
            redirect_stdout(io.StringIO()) as captured,
        ):
            report = env.Report(strict=True)
            env.hardware(report)
            self.assertEqual(report.errors, 0, captured.getvalue())
            files["/proc/mounts"] = "/dev/nvme0n1 /data1 xfs rw"
            env.hardware(report)
            self.assertEqual(report.errors, 1)

    def test_eight_cards_visible_subset_and_load(self):
        config = profile()
        config["CUDA_VISIBLE_DEVICES"] = "GPU-a1,2,6"
        with (
            patch.dict(os.environ, config, clear=True),
            patch.object(env, "query", side_effect=[gpu_csv(), "CUDA Version : 13.3"]),
            redirect_stdout(io.StringIO()) as result,
        ):
            report = env.Report(strict=True)
            env.gpu(report)
            self.assertEqual(report.errors, 0, result.getvalue())
            self.assertIn("允许的卡号 1,2,6，符合负载阈值的卡号 6", result.getvalue())

    def test_mismatched_count_is_not_a_schedule_override(self):
        with patch.dict(os.environ, profile(), clear=True), redirect_stdout(io.StringIO()) as result:
            for strict in (False, True):
                report = env.Report(strict)
                with patch.object(env, "query", side_effect=[gpu_csv(2), "CUDA Version : 13.3"]):
                    env.gpu(report)
                self.assertEqual((report.errors, report.warnings), (1, 0) if strict else (0, 1))
            self.assertIn("GPU_COUNT = 2，预期 8", result.getvalue())
            self.assertIn("允许的卡号 0,1", result.getvalue())

    def test_bad_inventory_does_not_pass(self):
        row = gpu_csv(1)
        for output in (
            "",
            row + row,
            row + row.replace("0, GPU-a0", "1, GPU-a0"),
            row.replace("0, GPU", "?, GPU"),
            row.replace(", 0, 0, NVIDIA", ", 0, 105, NVIDIA"),
        ):
            with patch.object(env, "query", return_value=output), self.assertRaises(ValueError):
                env.gpu_cards("fake")


class LauncherTests(unittest.TestCase):
    """复制入口脚本到临时目录，从仓库外执行。模拟显卡与程序，不能提交计算。"""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.repo = self.base / "FEP test"
        self.repo.mkdir()
        shutil.copy2(ROOT / "run_fep.sh", self.repo / "run_fep.sh")
        for name in (
            "environment",
            "config",
            "leap_build",
            "md_workflow",
            "hybrid_topology",
            "window_sampling",
        ):
            dest = self.repo / name
            dest.mkdir()
            for path in (ROOT / name).iterdir():
                if path.suffix in {".py", ".toml"} or path.name == "server.env":
                    shutil.copy2(path, dest / path.name)
        for fw in env.framework_dirs(ROOT):
            if (fw / "local_runtime.py").is_file():
                (self.repo / fw.name).symlink_to(fw)
        self.local = self.repo / "environment/server.local.env"
        self.amber = self.base / "Amber 26's $HOME"
        self.bin = self.amber / "bin"
        cmd = self.amber / "dat/leap/cmd"
        for directory in (self.bin, self.amber / "lib", cmd):
            directory.mkdir(parents=True)
        for name in ("leaprc.protein.ff14SB", "leaprc.water.tip3p"):
            (cmd / name).touch()
        self.amber_sh = self.amber / "amber.sh"
        self.amber_sh.write_text("export CUDA_VISIBLE_DEVICES=0,1\n")
        for name in ("pmemd.cuda", "tleap", "cpptraj"):
            self.stub(name, 'touch "$UNEXPECTED"\nexit 9\n')
        self.stub(
            "reduce",
            'if [ "$1" = -version ]; then echo reduce.4.17.261012 >&2; exit 2; fi\ntouch "$UNEXPECTED"\nexit 9\n',
        )
        propka = self.stub(
            "propka3",
            'if [ "$1" = --version ]; then echo propka3 3.5.1; exit; fi\ntouch "$UNEXPECTED"\nexit 9\n',
        )
        mpi = self.stub("mpirun", "echo 'mpirun (Open MPI) 5.0.8'\n")
        smi = self.stub(
            "nvidia-smi",
            "case $1 in\n--version) echo 'CUDA Version : 13.3';;\n"
            "--query-gpu=*) cat <<'GPU'\n" + gpu_csv(2) + "GPU\n;;\n*) exit 9;;\nesac\n",
        )
        self.environ = {
            "PATH": os.environ["PATH"],
            "PYTHONPATH": os.environ.get("PYTHONPATH", ""),
            "FEP_MPIRUN": str(mpi),
            "FEP_NVIDIA_SMI": str(smi),
            "PROPKA": str(propka),
            "CUDA_VISIBLE_DEVICES": "0",
            "UNEXPECTED": str(self.base / "unexpected"),
        }
        self.setup_args = ["setup", "--amberhome", str(self.amber), "--conda-prefix", sys.prefix]

    def stub(self, name, script):
        target = self.bin / name
        target.write_text("#!/bin/sh\n" + script)
        target.chmod(0o700)
        return target

    def launch(self, *args, expected=0):
        result = subprocess.run(
            [self.repo / "run_fep.sh", *args],
            cwd=self.base,
            text=True,
            capture_output=True,
            env=self.environ,
            check=False,
            timeout=30,
        )
        log = result.stdout + result.stderr
        self.assertFalse(Path(self.environ["UNEXPECTED"]).exists(), log)
        self.assertEqual(result.returncode, expected, log)
        return log

    def test_discover_and_preview_new_framework(self):
        """新目录只复制脚本及预览需要的元数据。替换父代编号，防止误读原目录的清单。"""
        source = ROOT / "ADI-98218_seed_10086"
        target = self.repo / "Future.VHH 03"
        before = self.launch("--list-frameworks").splitlines()
        for pattern in (
            "*.py",
            "*_*/*.py",
            "*_*/*.in",
            "4_build/**/residue_map.csv",
            "4_build/**/build_metrics.json",
        ):
            for path in source.glob(pattern):
                dest = target / str(path.relative_to(source)).replace("p246", "newParent")
                dest.parent.mkdir(exist_ok=True, parents=True)
                shutil.copyfile(path, dest)
        for name in (
            "design_manifest.csv",
            "transformation_manifest.csv",
            "0_initial_CIF/structure_sources.csv",
        ):
            data = (source / name).read_text().replace("p246", "newParent")
            (target / name).write_text(data)
        for name in ("his_protonation", "disulfide_review"):
            (self.repo / name).symlink_to(ROOT / name)
        self.environ["FEP_CONFIG"] = "/missing/profile"
        self.assertEqual(self.launch("--list-frameworks").splitlines(), sorted([*before, target.name]))
        del self.environ["FEP_CONFIG"]
        self.environ.pop("PYTHONPATH", None)
        self.launch(*self.setup_args, "--dry-run")
        # 临时仓库仅保留新框架，验证没有隐含的默认框架或固定数量。
        for name in before:
            link = self.repo / name
            self.assertTrue(link.is_symlink())
            link.unlink()
        self.assertEqual(self.launch("--list-frameworks").splitlines(), [target.name])
        self.launch(*self.setup_args, "--dry-run")
        self.environ["FEP_PYTHON"] = sys.executable
        for stage in range(12):
            with self.subTest(stage=stage):
                plan = self.launch(target.name, str(stage), "--all", "--dry-run")
                self.assertIn("newParent", plan)

    def test_incomplete_framework_does_not_block_setup(self):
        partial = self.repo / "incoming"
        partial.mkdir()
        (partial / "design_manifest.csv").touch()
        self.assertIn("incoming", self.launch("--list-frameworks").splitlines())
        self.assertIn("缺少 local_runtime.py", self.launch(*self.setup_args, "--dry-run"))
        self.assertIn("local_runtime.py", self.launch("incoming", "1", "--dry-run", expected=2))
        self.assertIn("--list-frameworks", self.launch("unknown", "1", "--dry-run", expected=2))

    def test_preview_create_and_keep_existing(self):
        self.environ["FEP_PYTHON"] = "/missing/old/python"
        preview = self.launch(*self.setup_args, "--dry-run")
        self.assertIn("AMBERHOME=" + shlex.quote(str(self.amber)), preview)
        self.assertFalse(self.local.exists())
        self.launch(*self.setup_args)
        self.assertEqual(self.local.read_text(), preview)
        self.assertEqual(self.local.stat().st_mode & 0o777, 0o600)
        self.assertIn("未覆盖", self.launch(*self.setup_args, "--cpu-jobs", "8", expected=2))
        self.assertEqual(self.local.read_text(), preview)

    def test_legacy_profile_is_read_only_and_new_profile_wins(self):
        legacy = self.repo / "server.local.env"
        old = self.launch(*self.setup_args, "--cpu-jobs", "3", "--dry-run")
        legacy.write_text(old)
        self.assertIn(f"文件 {legacy}", self.launch("doctor", "--his"))
        self.assertIn("未覆盖", self.launch(*self.setup_args, expected=2))
        self.assertEqual(legacy.read_text(), old)
        self.assertFalse(self.local.exists())
        self.local.write_text(self.launch(*self.setup_args, "--dry-run"))
        legacy.write_text("exit 9\n")
        self.assertIn(f"文件 {self.local}", self.launch("doctor", "--his"))

    def test_only_config_directory_controls_doctor(self):
        self.launch(*self.setup_args)
        self.assertFalse((self.repo / "server.local.env").exists())
        files = sorted((self.repo / "config").glob("*_config.toml"))
        self.assertEqual(len(files), 3)
        for file in files:
            (self.repo / file.name).write_text("[invalid")
            (self.base / file.name).write_text("[invalid")
        self.assertIn("第 11 步 FEP / MBAR", self.launch("doctor"))
        for file in files:
            with self.subTest(config=file.name):
                original = file.read_bytes()
                file.write_text("[invalid")
                self.assertIn("workflow 检查失败", self.launch("doctor", expected=1))
                file.write_bytes(original)

    def test_his_plan_uses_active_tools_without_writes(self):
        tools = self.base / "share directory/fep-vhh/amber26-py312"
        self.launch(*self.setup_args, "--user-tools", str(tools))
        saved = self.local.read_bytes()
        log = self.launch("setup", "--his", "--dry-run")
        self.assertIn(f"REDUCE_HET_DICT 4.17 → {tools}/reduce-dict-4.17", log)
        self.assertNotIn("GPU 规格", log)
        self.assertNotIn("REDUCE 4.17 →", log)
        self.assertNotIn("propka==", log)
        self.assertNotIn("gemmi==", log)
        self.assertFalse(tools.exists())
        self.assertEqual(saved, self.local.read_bytes())
        dictionary = self.amber / "dat/reduce_wwPDB_het_dict.txt"
        dictionary.write_text("mock dictionary")
        self.assertIn("无需安装", self.launch("setup", "--his"))
        self.assertFalse(tools.exists())

    def test_his_arguments_and_overrides(self):
        tools = self.base / "user"
        self.launch(*self.setup_args, "--user-tools", str(tools))
        self.launch("setup", "--install", expected=2)
        self.launch("setup", "--his", "--user-tools", str(tools), expected=2)
        self.launch("setup", "--his", "--dry-run", "--install", expected=2)
        self.environ["PROPKA"] = str(self.base / "invalid-propka")
        self.assertIn("未找到 PROPKA", self.launch("setup", "--his", expected=1))
        self.assertFalse(tools.exists())

    def test_unsafe_tools_directory_in_profile_is_rejected(self):
        alias = self.base / "link"
        alias.symlink_to(self.amber, target_is_directory=True)
        for target in (
            self.amber / "extras",
            Path(sys.prefix) / "packages",
            alias / "nested",
            self.repo,
        ):
            self.assertIn(
                "重叠", self.launch(*self.setup_args, "--user-tools", str(target), expected=2)
            )
        self.assertFalse(self.local.exists())

    def test_custom_profile_and_restricted_cards(self):
        self.launch(*self.setup_args, "--cpu-jobs", "2", "--gpu-ids", "0,1")
        log = self.launch("doctor", "--strict")
        self.assertIn(f"服务器配置 custom，文件 {self.local}", log)
        self.assertIn("允许的卡号 0，符合负载阈值的卡号 0", log)
        self.assertIn("CPU 并发 2", log)
        self.assertIn(f"PMEMD_MIN = {self.bin}/pmemd.cuda\n", log)
        self.assertNotIn("预期 8", log)
        self.assertIn("OPENMPI = 5.0.8", log)
        self.stub("pmemd.cuda_DPFP", 'touch "$UNEXPECTED"\nexit 9\n')
        log = self.launch("doctor", "--strict")
        self.assertIn(f"PMEMD_MIN = {self.bin}/pmemd.cuda_DPFP\n", log)

    def test_explicit_configuration_wins_and_missing_path_fails(self):
        custom = self.base / "chosen.env"
        self.environ["FEP_CONFIG"] = str(custom)
        self.assertIn("无法读取", self.launch("doctor", expected=2))
        self.assertIn("FEP_CONFIG", self.launch(*self.setup_args, expected=2))
        self.assertFalse(self.local.exists())
        custom.write_text(self.launch(*self.setup_args, "--dry-run"))
        self.local.write_text("exit 7\n")
        log = self.launch("doctor", "--strict")
        self.assertIn(f"服务器配置 custom，文件 {custom}", log)
        self.amber_sh.write_text("export AMBERHOME=/wrong/amber\n")
        self.assertIn("与配置的", self.launch("doctor", expected=2))

    def test_invalid_settings_do_not_create_file(self):
        for key, value in (
            ("--cpu-jobs", "0"),
            ("--gpu-ids", "0,0"),
            ("--amberhome", "./amber"),
            ("--conda-sh", "relative"),
        ):
            self.launch(*self.setup_args, key, value, expected=2)
            self.assertFalse(self.local.exists())

    def test_conda_hook_runs_once_and_rejects_wrong_environment(self):
        hook = self.base / "conda.sh"
        calls = self.base / "calls"
        self.environ.update(CALLS=str(calls), CONDA_PREFIX="/old/env", FEP_NVIDIA_SMI="/not-needed")
        self.amber_sh.write_text(
            'echo amber >> "$CALLS"\nexport AMBERHOME=' + shlex.quote(str(self.amber)) + "\n"
        )
        hook.write_text(
            'conda() {\n  echo "$1 $2" >> "$CALLS"\n  export CONDA_PREFIX="$2"\n  source "$AMBER_ENV"\n}\n'
        )
        self.launch(*self.setup_args, "--conda-sh", str(hook))
        log = self.launch("doctor", "--his", "--strict")
        self.assertIn("版本 4.17", log)
        self.assertIn("版本 3.5.1", log)
        self.assertNotIn("GPU 规格", log)
        self.assertEqual(calls.read_text().splitlines(), [f"activate {sys.prefix}", "amber"])
        hook.write_text("conda() { export CONDA_PREFIX=/wrong; }\n")
        self.assertIn("实际激活的环境", self.launch("doctor", "--his", expected=2))
        hook.write_text('conda() { export CONDA_PREFIX="$2"; }\n')
        self.assertIn("AMBERHOME 未设置", self.launch("doctor", "--his", expected=2))
        hook.write_text("conda() { return 1; }\n")
        self.assertIn("无法激活", self.launch("doctor", "--his", expected=2))

    def test_relative_config_and_incompatible_minimizer(self):
        chosen = self.base / "chosen.env"
        self.environ["FEP_CONFIG"] = chosen.name
        chosen.write_text(self.launch(*self.setup_args, "--dry-run"))
        self.assertIn(f"文件 {chosen}", self.launch("doctor", "--his"))
        self.environ["PMEMD_MIN"] = "/disabled/pmemd.cuda.MPI"
        for fw in env.framework_dirs(self.repo):
            self.assertIn("最小化不支持", self.launch(fw.name, "5", "--run", "--help", expected=2))

    def test_user_tools_and_missing_dictionary(self):
        self.launch(*self.setup_args)
        tools = self.base / "optional tools"
        self.environ["FEP_USER_TOOLS"] = str(tools)
        del self.environ["PROPKA"]
        propka = tools / "propka/bin/propka3"
        reduce = tools / "reduce-4.17/reduce_src/reduce"
        for target in (propka, reduce):
            target.parent.mkdir(parents=True)
            shutil.copy2(self.bin / target.name, target)
        dictionary = tools / "reduce-4.17/reduce_wwPDB_het_dict.txt"
        self.assertIn("REDUCE_HET_DICT 不可读", self.launch("doctor", "--his", expected=1))
        dictionary.write_text("mock dictionary")
        log = self.launch("doctor", "--his", "--strict")
        for path in (propka, reduce, dictionary):
            self.assertIn(str(path), log)
        self.environ["REDUCE"] = "/no-such/reduce"
        self.assertIn("未找到 REDUCE", self.launch("doctor", "--his", expected=1))
        self.assertIn("[提醒] 未找到 REDUCE", self.launch("doctor", "--strict"))


if __name__ == "__main__":
    unittest.main()
