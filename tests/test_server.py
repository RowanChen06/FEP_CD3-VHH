"""用虚拟显卡清单测试本机调度和锁，不占用服务器显卡。"""

import os
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Barrier
from types import SimpleNamespace
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "ADI-98218_seed_10086"))
from local_runtime import dispatch, eligible, ids, workers


class LocalTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        env = patch.dict(
            os.environ,
            FEP_GPU_IDS="0,1,2,3",
            CUDA_VISIBLE_DEVICES="0,1,2,3",
            FEP_GPU_LOCK_DIR=temp.name,
            FEP_MAX_GPU_MIB="1024",
            FEP_MAX_GPU_UTIL="5",
        )
        env.start()
        self.addCleanup(env.stop)
        self.cards = {
            "0": ("GPU-a0", 0, 0),
            "1": ("GPU-a1", 2048, 1),
            "2": ("GPU-a2", 0, 99),
            "3": ("GPU-a3", 0, 0),
        }
        self.args = SimpleNamespace(jobs=None, gpus=None)

    def test_visibility_and_user_subset(self):
        os.environ["CUDA_VISIBLE_DEVICES"] = "GPU-a3,0"
        self.assertEqual(eligible(self.cards, None), ["0", "3"])
        self.assertEqual(eligible(self.cards, "3"), ["3"])
        with self.assertRaises(ValueError):
            eligible(self.cards, "1")
        with self.assertRaises(ValueError):
            ids("1,1")

    def test_locks_busy_cards_and_limits(self):
        self.args.jobs = 1
        with patch("local_runtime.gpu_inventory", return_value=self.cards) as query:
            with workers(5, self.args, 20) as first:
                self.assertEqual(first, ["GPU-a0"])
                with workers(7, self.args, 5) as second:
                    self.assertEqual(second, ["GPU-a3"])
                    with self.assertRaises(RuntimeError), workers(8, self.args, 1):
                        self.fail("no slot should have been returned")
            self.args.jobs = 8
            with workers(8, self.args, 100) as available:
                self.assertEqual(available, ["GPU-a0", "GPU-a3"])
            self.assertEqual(query.call_count, 4)

    def test_work_queue_keeps_one_gpu_per_thread(self):
        sync = Barrier(2, timeout=5)

        def work(item, slot):
            if item < 2:
                sync.wait()
            return item, slot

        results = dispatch(list(range(16)), ["GPU-a0", "GPU-a3"], work)
        self.assertEqual([i for i, _ in results], list(range(16)))
        self.assertNotEqual(results[0][1], results[1][1])

    def test_cpu_never_probes_gpu(self):
        self.args.jobs = 3
        with patch("local_runtime.gpu_inventory", side_effect=AssertionError):
            with workers(4, self.args, 2) as slots:
                self.assertEqual(slots, [None, None])
