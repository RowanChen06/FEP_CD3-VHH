"""用临时文件和独立线程核对轨迹读取及人工确认。不调用模拟程序，不改动项目输入。"""

import json
import os
import shutil
import sys
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from synthetic_nc import make_trajectory

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "ADI-98218_seed_10086"), str(REPO)]

import fep_common as common

from md_workflow import config, review
from md_workflow.trajectory import NETCDF_LOCK, check_trajectory, reader
from window_sampling import engine, handoff, storage


class NetCDFTests(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.tmp = Path(scratch.name)

    def test_netcdf_lock_spans_open_read_close_and_exception(self):
        # 用另一线程非阻塞取锁，在打开、读取、异常关闭和退出后检查锁的边界。
        def available():
            if not NETCDF_LOCK.acquire(blocking=False):
                return False
            NETCDF_LOCK.release()
            return True

        events = []

        class Handle:
            def __init__(self, path, mode):
                events.append(("open", pool.submit(available).result(timeout=5)))

            def __enter__(self):
                return self

            def __exit__(self, *exc):
                events.append(("close", pool.submit(available).result(timeout=5)))

        with (
            ThreadPoolExecutor(max_workers=1) as pool,
            patch.dict(sys.modules, {"netCDF4": SimpleNamespace(Dataset=Handle)}),
        ):
            with self.assertRaisesRegex(ValueError, "bad frame"), reader()("mock.nc"):
                events.append(("read", pool.submit(available).result(timeout=5)))
                raise ValueError("bad frame")
            self.assertTrue(pool.submit(available).result(timeout=5))
        self.assertEqual(events, [("open", False), ("read", False), ("close", False)])

    def test_parallel_trajectory_verification(self):
        params = config.dynamics()["heat"]
        paths = [self.tmp / f"thread{i}.nc" for i in range(4)]
        for path in paths:
            make_trajectory(path, 2, 40, 200, 5)
        with ThreadPoolExecutor(max_workers=4) as pool:
            counts = list(pool.map(lambda path: check_trajectory(path, params, 2), paths * 4))
        self.assertEqual(counts, [40] * 16)


@contextmanager
def approval_copy(framework, sample):
    """只改临时目录中的表。复用原有 HIS 证据，构造尚未计算的第 6 步批准记录。"""
    fw = REPO / framework
    his = common.his_review()
    designs = {row["design_id"]: row for row in common.read_csv(fw / "design_manifest.csv")}
    child = common.Case(designs[sample], {}, "", "VHH")
    parent = common.Case(designs[child.row["parent_id"]], {}, "", "CD3-VHH")
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        third = root / common.STAGES[3]
        third.mkdir()
        main = third / his.his.TABLE
        for name in (his.his.TABLE, his.his.DETAILS, his.his.EXCEPTIONS):
            shutil.copyfile(fw / third.name / name, third / name)
        (third / "his_evidence").symlink_to(fw / third.name / "his_evidence")
        (root / common.STAGES[2]).symlink_to(fw / common.STAGES[2])
        with (
            patch.object(common, "ROOT", root),
            patch.object(review, "ROOT", root),
            patch.object(handoff, "ROOT", root),
            patch.object(his, "HERE", third),
            patch.dict(os.environ, FEP_HIS_PH="7.35"),
            patch("subprocess.run", side_effect=AssertionError("离线复核不能调用外部程序")),
        ):
            for case, quality in ((child, "REVIEW"), (parent, "PASS")):
                path = case.directory(3) / his.SNAPSHOT
                path.parent.mkdir(parents=True)
                shutil.copyfile(fw / path.relative_to(root), path)
                case.directory(6).mkdir(parents=True)
                (case.directory(6) / "check_summary.json").write_text(
                    json.dumps({"quality": quality, "final_restart": "min2.rst7"})
                )
                common.receipt(case, 6, "check").write_text(case.name)
            minimum = root / common.MIN_CHECK_DIR / "min_review.csv"
            row = dict(
                zip(review.FIELDS, (*review.key(child), "GMAX", "APPROVE", "已复核"), strict=True)
            )
            common.write_csv(minimum, [row])
            yield child, parent, main, minimum


class ApprovalTests(unittest.TestCase):
    def test_withdraw_his_from_one_design_in_either_framework(self):
        for fw, sample in (
            ("ADI-98218_seed_10086", "p246_f025_rep11"),
            ("h-NbBCII10", "p602_f035_rep11"),
        ):
            with self.subTest(framework=fw), approval_copy(fw, sample) as data:
                child, parent, main, _ = data
                guards = [handoff.EndpointApprovals(case) for case in (child, parent)]
                his = common.his_review()
                with patch.object(his, "approved_states", wraps=his.approved_states) as validate:
                    for gate in guards:
                        gate.check_unchanged()
                        gate.check_unchanged()
                    self.assertEqual(validate.call_count, 2)
                rows = common.read_csv(main)
                selected = next(r for r in rows if r["sample"] == sample and r["system"] == "VHH")
                selected["note"] = "只改备注"
                common.write_csv(main, rows)
                guards[0].check_unchanged()
                selected["confirmed"] = "HOLD"
                common.write_csv(main, rows)
                guards[1].check_unchanged()
                with self.assertRaisesRegex(ValueError, "尚未确认"):
                    guards[0].check_unchanged()
                selected["confirmed"] = "YES"
                shared = next(r for r in rows if r["scope"] == "SHARED")
                shared["confirmed"] = "PENDING"
                common.write_csv(main, rows)
                for gate in guards:
                    with self.assertRaisesRegex(ValueError, "尚未确认"):
                        gate.check_unchanged()
                shared["confirmed"] = "YES"
                # 两支同时改成相同的另一种模板，仍须与当时生成 PDB 的快照一致。
                for row in rows:
                    if row["sample"] == sample:
                        row["manual_state"] = "HIP"
                common.write_csv(main, rows)
                with self.assertRaisesRegex(ValueError, "已生成"):
                    guards[0].check_unchanged()

    def test_pending_npt_extension_blocks_launch_even_with_cached_approvals(self):
        from md_workflow import segments

        with approval_copy("ADI-98218_seed_10086", "p246_f025_rep11") as data:
            child, parent, _, _ = data
            gate = handoff.EndpointApprovals(child)
            other = handoff.EndpointApprovals(parent)
            job = SimpleNamespace(watch={}, tables=(gate,))
            job.unchanged = lambda: handoff.Job.unchanged(job)
            job.unchanged()
            path = segments.table(8)
            path.parent.mkdir()
            values = (child.name, child.system, "npt3", "a" * 64, "2000", "EXTEND", "continue")
            common.write_csv(path, [dict(zip(segments.PLAN, values, strict=True))])
            other.check_unchanged()
            with self.assertRaisesRegex(ValueError, "未完成"):
                engine.execute(job, "dummy", "0", path.parent, "", "", "", False)

    def test_minimum_withdrawal_blocks_launch_and_publication(self):
        with approval_copy("h-NbBCII10", "p602_f035_rep11") as data:
            child, parent, _, minimum = data
            gate = handoff.EndpointApprovals(child)
            other = handoff.EndpointApprovals(parent)
            job = SimpleNamespace(watch={}, tables=(gate,))
            job.unchanged = lambda: handoff.Job.unchanged(job)
            job.unchanged()
            rows = common.read_csv(minimum)
            rows[0]["reason"] = "修改说明，仍批准"
            common.write_csv(minimum, rows)
            job.unchanged()
            approved = minimum.read_bytes()
            for key, value in (("decision", "HOLD"), ("reason", ""), ("check_sha256", "inactive")):
                common.write_csv(minimum, [{**rows[0], key: value}])
                with self.assertRaisesRegex(ValueError, "第 6 步"):
                    engine.execute(job, "dummy", "0", minimum.parent, "", "", "", False)
                other.check_unchanged()
            minimum.write_bytes(approved)
            job.unchanged()
            # 模拟轨迹求摘要期间撤销批准。禁止在失效后发布本段完成记录。
            record = minimum.parent / "prod_001.complete.json"
            folder = storage.attempt(minimum.parent, "synthetic")
            output = folder / "trajectory.nc"
            output.write_bytes(b"placeholder")

            def revoke(path):
                result = common.digest(path)
                minimum.unlink()
                return result

            with (
                patch.object(storage, "digest", side_effect=revoke),
                self.assertRaisesRegex(ValueError, "第 6 步"),
            ):
                storage.seal(record, {}, folder, [output], {}, "mock", before_publish=job.unchanged)
            self.assertFalse(record.exists())
            self.assertTrue(output.exists())
            other.check_unchanged()
            minimum.write_bytes(approved)
            job.unchanged()
            (child.directory(6) / "check_summary.json").write_text(
                '{"quality":"PASS","final_restart":"min2.rst7"}'
            )
            with self.assertRaisesRegex(ValueError, "端点记录"):
                job.unchanged()


if __name__ == "__main__":
    unittest.main()
