"""「去除批次效应」 with Harmony (zmap_harmony) and the C4 job's Harmony step (zmap_annotate_c4.compute_embedding)."""

import importlib.util
import json
import shutil
import tempfile
import unittest
from pathlib import Path

import h5py

from zmap_harmony import NotHarmony, answer, harmony_plan, question, update, wants_harmony
from zmap_embedding import build_grid

HALEY = Path(__file__).resolve().parent.parent / "uploads/23f6a27d88e38106152e147c370c5d7d/Haley_14hpf_10pct.h5ad"


class WantsTests(unittest.TestCase):
    def test_requests(self):
        for text in ("帮我去除批次效应", "用 harmony 去批次", "做一下批次校正", "整合一下这些样本", "remove the batch effect",
                     "run harmony on my data", "correct for batch", "batch correction please", "用 harmony 校正后评估一下"):
            with self.subTest(text=text):
                self.assertTrue(wants_harmony(text))

    def test_not_requests(self):
        for text in ("评估一下批次效应", "how strong is the batch effect", "用 scib 算 iLISI，只评估 X_pca_harmony",
                     "画 X_pca_harmony", "harmony 去批次的效果怎么样"):
            with self.subTest(text=text):
                self.assertFalse(wants_harmony(text))


@unittest.skipUnless(HALEY.is_file(), "needs the Haley upload")
class PlanTests(unittest.TestCase):
    def plan(self, text="去除批次效应"):
        with h5py.File(HALEY, "r") as dataset:
            return harmony_plan(HALEY, dataset, text)

    def test_defaults_and_changes(self):
        plan = self.plan()
        self.assertEqual(plan["harmony"]["batch_key"], "sample")
        self.assertEqual((plan["harmony"]["theta"], plan["harmony"]["lambda"]), (2.0, 1.0))
        self.assertIn("X_pca_harmony_theta2_lambda1", question(plan))   # the parameters are in the name
        update(plan, "theta 4 max_iter 20")
        self.assertIn("X_pca_harmony_theta4_lambda1_iter20、X_umap_harmony_theta4_lambda1_iter20", question(plan))
        self.assertNotIn("_new", question(plan))
        self.assertNotIn("不重新计算", question(plan))
        self.assertEqual(plan["pca_source"], "X_pca")            # the file's own PCA, not recomputed or saved again
        self.assertNotIn("X_pca_new", question(plan))
        self.assertIsNone(build_grid(plan)[0].get("pca_key"))
        self.assertEqual(answer(plan, "theta 1 lambda 0.5")[0], "changed")
        self.assertEqual((plan["harmony"]["theta"], plan["harmony"]["lambda"]), (1.0, 0.5))
        self.assertEqual(answer(plan, "批次用 condition")[0], "changed")
        self.assertEqual(plan["harmony"]["batch_key"], "condition")
        self.assertEqual(answer(plan, "用现有的 X_pca，不算 umap")[0], "changed")
        self.assertEqual((plan["pca_source"], plan["targets"]), ("X_pca", []))
        self.assertEqual(answer(plan, "确认")[0], "confirm")
        self.assertEqual(answer(plan, "取消")[0], "cancel")
        with self.assertRaises(NotHarmony):
            answer(plan, "theta 50")
        with self.assertRaises(NotHarmony):
            answer(plan, "theta 1 2")

    @unittest.skipUnless(importlib.util.find_spec("harmonypy") and importlib.util.find_spec("scanpy"),
                         "needs harmonypy and scanpy")
    def test_job_corrects_the_components(self):
        import numpy as np

        import zmap_annotate_c4 as c4
        from zmap_embedding import build_grid

        plan = self.plan()
        job = {"grid": build_grid(plan), "pca_source": plan["pca_source"], "matrix_kind": "counts",
               "harmony": {k: v for k, v in plan["harmony"].items() if k != "batches"}}
        with tempfile.TemporaryDirectory() as folder:
            run_dir = Path(folder)
            shutil.copyfile(HALEY, run_dir / "input.h5ad")
            c4.compute_embedding(run_dir, {"embedding": job, "count_layer": "raw_nolog"})
            arrays = np.load(run_dir / "embedding.npz")
            self.assertFalse([k for k in arrays.files if k.startswith("obsm__X_pca") and "harmony" not in k])
            with h5py.File(HALEY, "r") as dataset:
                before = dataset["obsm/X_pca"][()]
            after = arrays["obsm__X_pca_harmony_theta2_lambda1"]
            self.assertEqual(after.shape, before.shape)
            self.assertFalse(np.allclose(before, after))
            self.assertEqual(arrays["obsm__X_umap_harmony_theta2_lambda1"].shape, (before.shape[0], 2))

    def run_job(self, text):
        import numpy as np

        import zmap_annotate_c4 as c4
        from zmap_embedding import build_grid

        plan = self.plan()
        update(plan, text)
        job = {"grid": build_grid(plan), "pca_source": plan["pca_source"], "matrix_kind": "counts",
               "harmony": {k: v for k, v in plan["harmony"].items() if k != "batches"}}
        with tempfile.TemporaryDirectory() as folder:
            run_dir = Path(folder)
            shutil.copyfile(HALEY, run_dir / "input.h5ad")
            c4.compute_embedding(run_dir, {"embedding": job, "count_layer": "raw_nolog"})
            arrays = dict(np.load(run_dir / "embedding.npz"))
            result = json.loads((run_dir / "result.json").read_text())
        return plan, arrays, result["embedding_params"]["grid"][0]

    @unittest.skipUnless(importlib.util.find_spec("scanorama") and importlib.util.find_spec("scanpy"),
                         "needs scanorama and scanpy")
    def test_scanorama_job(self):
        plan, arrays, run = self.run_job("用 scanorama，alpha 0.2")
        self.assertEqual(plan["harmony"]["method"], "scanorama")
        corrected = arrays["obsm__X_scanorama_knn20_sigma15_alpha0p2"]
        self.assertEqual(corrected.shape[0], 838)
        self.assertEqual(arrays["obsm__X_umap_scanorama_knn20_sigma15_alpha0p2"].shape, (838, 2))
        self.assertTrue(run["harmony"]["scanorama"])                    # the version is recorded

    @unittest.skipUnless(importlib.util.find_spec("scvi") and importlib.util.find_spec("scanpy"), "needs scvi-tools")
    def test_scvi_job(self):
        plan, arrays, run = self.run_job("use scvi, n_latent 10, max_epochs 5")
        self.assertEqual(plan["harmony"]["method"], "scvi")
        self.assertEqual(arrays["obsm__X_scVI_latent10_layers2_epochs5"].shape, (838, 10))
        self.assertEqual(arrays["obsm__X_umap_scVI_latent10_layers2_epochs5"].shape, (838, 2))
        self.assertEqual(run["harmony"]["epochs_trained"], 5)

    def test_methods_in_the_plan(self):
        plan = self.plan()
        self.assertIn("「用 scVI」", question(plan))
        update(plan, "用 scVI")
        self.assertEqual((plan["harmony"]["method"], plan["harmony"]["n_latent"]), ("scvi", 30))
        self.assertIn("X_scVI_latent30_layers2", question(plan))
        update(plan, "用 Harmony，theta 4")
        self.assertEqual((plan["harmony"]["method"], plan["harmony"]["theta"]), ("harmony", 4.0))


class EnvironmentMessageTests(unittest.TestCase):
    """C4's 「make the environment」 answer reaches the user in their language, with a command for Python 3.12."""

    def test_install_message(self):
        import zmap_annotate_c4 as c4
        from zmap_dialog import c4_message
        from zmap_i18n import set_language

        text = c4.integrate_install("/c4/home/me/anaconda3/envs/integrate/bin/python", missing=True)
        self.assertIn("python=3.12", text)
        self.assertIn("scvi-tools>=1.2", text)
        self.assertIn("还没有 Scanorama / scVI 的环境", c4_message(text))
        set_language("en")
        try:
            shown = c4_message(c4.integrate_install("/c4/home/me/anaconda3/envs/integrate/bin/python", missing=False))
        finally:
            set_language("zh")
        self.assertIn("remove it and make it again", shown)
        self.assertIn("/c4/home/me/anaconda3/bin/conda env remove -y -n integrate", shown)

    def test_sparse_arrays_get_getnnz(self):
        import numpy as np
        import scipy.sparse as sp

        import zmap_annotate_c4 as c4

        c4.sparse_compat()
        matrix = sp.csr_array(np.array([[0, 1, 2], [0, 0, 3]]))
        self.assertEqual(list(matrix.getnnz(axis=1)), [2, 1])
        self.assertEqual(matrix.getnnz(), 3)


if __name__ == "__main__":
    unittest.main()
