"""「用 ZMAP 注释」end to end, with C4 played by a temporary directory, a fake sbatch and a stand-in zmap-tools."""

import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import textwrap
import unittest
from unittest.mock import patch

from zmap_uploads import saved_dataset

ROOT = Path(__file__).resolve().parent.parent
HALEY = next(ROOT.glob("uploads/*/Haley_14hpf_10pct.h5ad"), None)
REGISTRY = ROOT / "registry" / "derived"

FAKE_ZMAP = '''
import h5py
import pandas as pd


def predict_baseline2(path, *, model="baseline2", count_layer=None, device="cpu", **_):
    with h5py.File(path, "r") as f:
        obs = f["obs"]
        index = obs.attrs.get("_index", "_index")
        names = [v.decode() if isinstance(v, bytes) else str(v) for v in obs[index][:]]
    labels = ["presomitic_meso", "spinal_cord_progenitor", "periderm"] if model == "baseline2" else ["mesoderm", "neural"]
    pred = pd.DataFrame({
        "cell_id": names,
        "pred_label": [labels[i % len(labels)] for i in range(len(names))],
        "pred_max_proba": [0.95 if i % 5 else 0.5 for i in range(len(names))],
        "pred_time": [14.0] * len(names), "pred_time_prob": [0.7] * len(names),
        "pred_stage": ["Segmentation"] * len(names), "pred_stage_prob": [0.9] * len(names)})
    pred["pred_label_thr"] = [l if p >= 0.8 else "unassigned" for l, p in zip(pred.pred_label, pred.pred_max_proba)]
    pred.attrs["zmap_baseline2"] = {"threshold": 0.8, "count_layer": count_layer}
    coverage = pd.DataFrame({"hvg_gene": ["a", "b", "c"], "is_present": [True, True, False]})
    return pred, coverage
'''

FAKE_ENCODER = '''
from pathlib import Path
import numpy as np


class Reducer:
    embedding_ = np.arange(2000, dtype=np.float32).reshape(1000, 2)


def apply_encoder(adata, *, layer_key="raw_nolog", device="cpu", **_):
    adata.obsm["X_pca_pred"] = np.zeros((adata.n_obs, 4), dtype=np.float32)
    adata.uns["zmap_encoder"] = {"layer_key": layer_key, "n_hvg_present_in_query": 3}


def zmap_projection(adata, *, out_umap_key="X_umap_proj", **_):
    adata.obsm[out_umap_key] = np.stack([np.arange(adata.n_obs), -np.arange(adata.n_obs)], axis=1).astype(np.float32)
    adata.uns["zmap_projection"] = {"umap_reducer_source": "test"}


def _resolve_umap_reducer_path(path):
    return Path("reducer.joblib"), "test"


def _load_umap_reducer_with_compat(path, mmap_mode="r"):
    return Reducer(), "direct"


def _resolve_ref_h5ad_path():
    return None, "none"
'''

FAKE_RSCRIPT = r'''#!/bin/sh
# Stand-in for Rscript --vanilla: "-e" prints a version; a script path writes scdblfinder.tsv for the cells in DIR.
if [ "$2" = "-e" ]; then printf 1.20.0; exit 0; fi
exec {python} -c "
import sys
from pathlib import Path
d = Path(sys.argv[1])
cells = d.joinpath('cells.txt').read_text().split()
rows = ['%s\t%.3f\t%s' % (c, (i % 50) / 50, 'doublet' if i % 50 > 45 else 'singlet') for i, c in enumerate(cells)]
d.joinpath('scdblfinder.tsv').write_text('cell\tscore\tclass\n' + '\n'.join(rows) + '\n')
d.joinpath('scdblfinder.version').write_text('1.20.0')
" "$3"
'''

FAKE_SBATCH = '''#!/bin/sh
# Run the --wrap command right away, as if the job finished instantly.
for arg in "$@"; do case "$arg" in --wrap=*) cmd="${arg#--wrap=}";; esac; done
sh -c "$cmd" >/dev/null 2>&1
echo 4242
'''


@unittest.skipUnless(HALEY and REGISTRY.is_dir(), "needs the Haley upload and registry/derived")
class AnnotateEndToEndTests(unittest.TestCase):
    def setUp(self):
        try:
            import pandas  # noqa: F401
        except ImportError:
            self.skipTest("pandas not installed")
        self.tmp = TemporaryDirectory()
        root = Path(self.tmp.name)
        self.c4 = root / "c4"
        self.c4.mkdir()
        package = root / "fake" / "zmap" / "predict"
        package.mkdir(parents=True)
        (package.parent / "__init__.py").write_text("")
        (package / "__init__.py").write_text("from .baseline2 import predict_baseline2\n\n\ndef baseline2(*args, **kwargs):\n"
                                             "    pass\n")   # like zmap-tools: a function shadows the module name
        (package / "baseline2.py").write_text(FAKE_ZMAP)
        (package / "encoder_pipeline.py").write_text(FAKE_ENCODER)
        bin_dir = root / "bin"
        bin_dir.mkdir()
        for name, body in (("sbatch", FAKE_SBATCH), ("squeue", "#!/bin/sh\n"), ("sacct", "#!/bin/sh\necho COMPLETED\n")):
            (bin_dir / name).write_text(body)
            (bin_dir / name).chmod(0o755)
        self.env = dict(os.environ, PATH=f"{bin_dir}:{os.environ['PATH']}", PYTHONPATH=str(root / "fake"))
        self.uploads = root / "uploads"
        upload = self.uploads / ("a" * 32)
        upload.mkdir(parents=True)
        shutil.copyfile(HALEY, upload / HALEY.name)
        self.context = {"upload_id": "a" * 32, "name": HALEY.name}

    def tearDown(self):
        self.tmp.cleanup()

    def fake_c4(self, args, upload=None, timeout=60):
        import json
        from zmap_annotate import LOADER, program_input

        stdin = program_input(upload.read_bytes() if upload else b"")
        done = subprocess.run([sys.executable, "-B", "-c", LOADER] + args, input=stdin, capture_output=True,
                              cwd=self.c4, env=self.env, timeout=120)
        self.assertEqual(done.returncode, 0, done.stderr.decode())
        return json.loads(done.stdout)

    def test_plan_submit_result(self):
        import anndata
        import zmap_dialog

        with patch.object(zmap_dialog, "call_annotate", self.fake_c4), patch.object(zmap_dialog, "UPLOADS", self.uploads), \
                patch.dict(zmap_dialog.CONFIG, {"zmap_tools_python": sys.executable}):
            dialog = zmap_dialog.Dialog()
            plan = dialog.annotate(self.context)
            self.assertIn("submit_token", plan, plan["message"])
            self.assertIn("raw_nolog", plan["message"])
            self.assertRegex(plan["run_id"], r"^annot-[0-9a-f]{24}$")
            reply = dialog.submit(plan["submit_token"])
            self.assertIn("ZMAP_CellType_predicted", reply["message"])
            self.assertTrue((self.c4 / "runs" / "zmap_annotate" / plan["run_id"] / "input.h5ad").is_file())
            new = reply["dataset_context"]
            self.assertNotEqual(new["upload_id"], self.context["upload_id"])

            again = dialog.annotate(self.context)          # same bytes: same run, no second upload or file
            self.assertEqual(again["run_id"], plan["run_id"])
            self.assertEqual(again["dataset_context"]["upload_id"], new["upload_id"])

        annotated = anndata.read_h5ad(saved_dataset(self.uploads, new["upload_id"]))
        original = anndata.read_h5ad(HALEY)
        self.assertEqual(annotated.shape, original.shape)
        labels = annotated.obs["ZMAP_CellType_predicted"]
        self.assertEqual(str(labels.dtype), "category")
        self.assertEqual(int((labels == "unassigned").sum()), sum(1 for i in range(len(labels)) if i % 5 == 0))
        self.assertAlmostEqual(float(annotated.obs["ZMAP_time_predicted"].iloc[0]), 14.0)
        self.assertIn("zmap_annotation_history", annotated.uns)
        import pandas as pd

        for column in original.obs.columns:
            pd.testing.assert_series_equal(annotated.obs[column], original.obs[column], obj=column)
        self.assertTrue((HALEY.stat().st_size > 0) and "ZMAP_CellType_predicted" not in original.obs)

    def test_projection_into_zmap_umap(self):
        import anndata
        import zmap_dialog

        with patch.object(zmap_dialog, "call_annotate", self.fake_c4), patch.object(zmap_dialog, "UPLOADS", self.uploads), \
                patch.dict(zmap_dialog.CONFIG, {"zmap_tools_python": sys.executable}):
            dialog = zmap_dialog.Dialog()
            plan = dialog.annotate(self.context, projection=True)
            self.assertIn("UMAP", plan["message"])
            reply = dialog.submit(plan["submit_token"])
            options = {o["chart"]["kind"]: o["chart"] for o in reply.get("plot_options", [])}
            chart = options.get("projection")
            self.assertIsNotNone(chart, reply["message"])
            self.assertEqual(chart["background_cells"], 1000)   # all of the (small) fake reference
            threshold = options["distribution"]                    # the movable threshold, linked to the ZMAP UMAP
            self.assertEqual(threshold["column"], "ZMAP_CellType_predicted_prob")
            self.assertEqual(threshold["linked"]["key"], "X_umap_zmap")
            self.assertIn("概率阈值是 0.8", reply["message"])
            plain = dialog.annotate(self.context)                   # plain annotation is a separate run
            self.assertNotEqual(plain["run_id"], plan["run_id"])
        new = reply["dataset_context"]
        annotated = anndata.read_h5ad(saved_dataset(self.uploads, new["upload_id"]))
        self.assertEqual(annotated.obsm["X_umap_zmap"].shape, (annotated.n_obs, 2))
        self.assertAlmostEqual(float(annotated.obsm["X_umap_zmap"][3, 0]), 3.0, places=4)

    def test_doublets_both_methods(self):
        """Real Scrublet (scanpy); scDblFinder played by a stand-in Rscript."""
        try:
            import scanpy  # noqa: F401
        except ImportError:
            self.skipTest("scanpy not installed")
        import anndata
        import zmap_dialog

        rscript = Path(self.tmp.name) / "bin" / "Rscript"
        rscript.write_text(FAKE_RSCRIPT.replace("{python}", sys.executable))
        rscript.chmod(0o755)
        with patch.object(zmap_dialog, "call_annotate", self.fake_c4), patch.object(zmap_dialog, "UPLOADS", self.uploads), \
                patch.dict(zmap_dialog.CONFIG, {"zmap_tools_python": sys.executable, "doublet_rscript": str(rscript)}):
            dialog = zmap_dialog.Dialog()
            plan = dialog.doublets(self.context, ["scrublet", "scdblfinder"])
            self.assertIn("submit_token", plan, plan["message"])
            self.assertIn("obs.sample", plan["message"])
            reply = dialog.submit(plan["submit_token"])
            options = reply.get("plot_options", [])
            self.assertEqual(len(options), 3, reply["message"])
            compare = options[2]["chart"]
            self.assertEqual(compare["kind"], "score_compare")
            self.assertEqual(len(compare["x"]), 838)
            self.assertEqual(options[0]["chart"]["kind"], "distribution")
            self.assertIn("Spearman", reply["message"])
        new = reply["dataset_context"]
        annotated = anndata.read_h5ad(saved_dataset(self.uploads, new["upload_id"]))
        for column in ("doublet_score_scrublet", "doublet_scrublet", "doublet_score_scdblfinder", "doublet_class_scdblfinder"):
            self.assertIn(column, annotated.obs)
        scores = annotated.obs["doublet_score_scrublet"]
        self.assertTrue(((scores >= 0) & (scores <= 1)).all())
        self.assertEqual(set(annotated.obs["doublet_class_scdblfinder"].astype(str)), {"singlet", "doublet"})

    def test_batch_effect_scib(self):
        """Real scib-metrics Benchmarker on Haley (skipped where scib-metrics is not installed)."""
        try:
            import scib_metrics  # noqa: F401
        except ImportError:
            self.skipTest("scib-metrics not installed")
        import zmap_dialog

        with patch.object(zmap_dialog, "call_annotate", self.fake_c4), patch.object(zmap_dialog, "UPLOADS", self.uploads), \
                patch.dict(zmap_dialog.CONFIG, {"scib_python": sys.executable}):
            dialog = zmap_dialog.Dialog()
            plan = dialog.batch_job(self.context, "评估一下批次效应", ["aggregate", "bio", "ilisi", "kbet", "pcr", "scib_batch"])
            self.assertIn("submit_token", plan, plan["message"])
            self.assertIn("obs.sample", plan["message"])
            self.assertIn("obs.harmony_annot", plan["message"])
            self.assertIn("完全相同", plan["message"])          # Haley's X_pca and X_pca_harmony are the same numbers
            reply = dialog.submit(plan["submit_token"])
        self.assertEqual(reply["chart"]["kind"], "scib", reply["message"])
        self.assertEqual(reply["chart"]["embeddings"][0], "X_pca（校正前）")
        self.assertNotIn("Unintegrated", reply["message"] + json.dumps(reply["chart"], ensure_ascii=False))
        self.assertEqual(len(reply["chart"]["embeddings"]), 2)                # X_pca and X_pca_harmony, nothing added
        values = [v for row in reply["chart"]["values"] for v in row if v is not None]
        self.assertTrue(values and all(0 <= v <= 1 for v in values))
        self.assertIn("iLISI", reply["message"])
        self.assertIn("批次标签解释了", reply["message"])
        self.assertIsNotNone(dialog.last_batch)
        self.assertEqual(dialog.last_batch["spec"]["batch_key"], "sample")

    def test_doublet_targeted_panel_declined(self):
        import zmap_dialog

        merfish = next(ROOT.glob("uploads/*/ZMAP_time_group_id_12_*.h5ad"), None)
        if merfish is None:
            self.skipTest("needs the MERFISH upload")
        upload = self.uploads / ("b" * 32)
        upload.mkdir()
        shutil.copyfile(merfish, upload / merfish.name)
        with patch.object(zmap_dialog, "call_annotate", self.fake_c4), patch.object(zmap_dialog, "UPLOADS", self.uploads):
            reply = zmap_dialog.Dialog().doublets({"upload_id": "b" * 32, "name": merfish.name}, ["scrublet"])
        self.assertNotIn("submit_token", reply)
        self.assertIn("486", reply["message"])

    def test_recompute_pca_umap_as_new_keys(self):
        """Real scanpy on C4's side: existing X_pca / X_umap are kept and the new ones saved as X_pca_new / X_umap_new."""
        try:
            import scanpy  # noqa: F401
            import umap  # noqa: F401
        except ImportError:
            self.skipTest("scanpy / umap-learn not installed")
        import anndata
        import h5py
        import numpy as np
        import zmap_dialog
        from zmap_embedding import computation_plan, confirm_question

        source = self.uploads / self.context["upload_id"] / HALEY.name
        with h5py.File(source, "r") as dataset:
            plan = computation_plan(dataset, "重新算一下 pca 和 umap")
        self.assertEqual(plan["existing"], ["X_pca", "X_umap"])
        self.assertEqual(plan["outputs"], {"pca": "X_pca_new", "umap": "X_umap_new"})
        self.assertIn("X_pca_new", confirm_question(plan))
        with patch.object(zmap_dialog, "call_annotate", self.fake_c4), patch.object(zmap_dialog, "UPLOADS", self.uploads), \
                patch.dict(zmap_dialog.CONFIG, {"zmap_tools_python": sys.executable}):
            dialog = zmap_dialog.Dialog()
            planned = dialog.embedding_job(self.context, plan)
            self.assertIn("submit_token", planned, planned["message"])
            reply = dialog.submit(planned["submit_token"])
            self.assertEqual([o["label"] for o in reply["plot_options"]], ["X_umap_new", "X_pca_new"], reply["message"])
            self.assertEqual(reply["plot_options"][1]["chart"]["kind"], "embedding")
            self.assertIn("(", reply["plot_options"][1]["chart"]["x_label"], "variance share from uns/pca_new")
        new = reply["dataset_context"]
        result = anndata.read_h5ad(saved_dataset(self.uploads, new["upload_id"]))
        original = anndata.read_h5ad(HALEY)
        self.assertEqual(result.obsm["X_pca_new"].shape, (838, 50))
        self.assertEqual(result.obsm["X_umap_new"].shape, (838, 2))
        np.testing.assert_array_equal(result.obsm["X_umap"], original.obsm["X_umap"])
        np.testing.assert_array_equal(result.obsm["X_pca"], original.obsm["X_pca"])
        self.assertAlmostEqual(float(result.uns["pca_new"]["variance_ratio"].sum()) < 1, True)

    def test_umap_parameter_grid(self):
        """Several knn values: one UMAP each (from the existing X_pca), saved under their own keys, shown side by side."""
        try:
            import scanpy  # noqa: F401
            import umap  # noqa: F401
        except ImportError:
            self.skipTest("scanpy / umap-learn not installed")
        import anndata
        import h5py
        import zmap_dialog
        from zmap_embedding import computation_plan, params_answer, params_question

        with h5py.File(self.uploads / self.context["upload_id"] / HALEY.name, "r") as dataset:
            plan = computation_plan(dataset, "重新算 umap")
        self.assertIn("近邻数", params_question(plan))
        answer, plan = params_answer(plan, "knn 5, 30")
        self.assertEqual(answer, "changed")
        self.assertIn("X_umap_nn5", params_question(plan))
        self.assertEqual(params_answer(plan, "确认")[0], "confirm")
        with patch.object(zmap_dialog, "call_annotate", self.fake_c4), patch.object(zmap_dialog, "UPLOADS", self.uploads), \
                patch.dict(zmap_dialog.CONFIG, {"zmap_tools_python": sys.executable}):
            dialog = zmap_dialog.Dialog()
            planned = dialog.embedding_job(self.context, plan)
            reply = dialog.submit(planned["submit_token"])
        labels = [o["label"] for o in reply["plot_options"]]
        self.assertEqual(labels, ["并排对比", "X_umap_nn5", "X_umap_nn30"], reply["message"])   # grid order
        grid = reply["plot_options"][0]["chart"]
        self.assertEqual(grid["kind"], "embedding_grid")
        self.assertEqual(sorted(p["title"] for p in grid["panels"]), ["knn=30", "knn=5"])
        new = reply["dataset_context"]
        result = anndata.read_h5ad(saved_dataset(self.uploads, new["upload_id"]))
        self.assertEqual(result.obsm["X_umap_nn5"].shape, (838, 2))
        self.assertFalse((result.obsm["X_umap_nn5"] == result.obsm["X_umap_nn30"]).all())
        self.assertNotIn("X_pca_new", result.obsm, "UMAP alone reuses the existing X_pca")

    def test_receive_checks_the_bytes(self):
        from zmap_annotate import file_sha256

        reply = self.fake_c4(["--receive", "annot-" + "0" * 24], upload=HALEY)
        self.assertEqual(reply["sha256"], file_sha256(HALEY))
        bad = self.fake_c4(["--run-id", "not-a-run"])
        self.assertEqual(bad["state"], "blocked")


class DoubletCueTests(unittest.TestCase):
    def test_cues(self):
        from zmap_doublets import choice_in, methods_in, wants_doublets

        for text in ("算一下双细胞分数", "Can you help me calculate the doublet score for this dataset?", "用 scrublet 检测双细胞",
                     "run doublet detection"):
            self.assertTrue(wants_doublets(text), text)
        for text in ("RA 组有多少个双细胞", "哪些细胞被预测为双细胞", "distribution of doublet_score", "predicted_doublets 有哪些值"):
            self.assertFalse(wants_doublets(text), text)
        self.assertEqual(methods_in("算双细胞"), [])
        self.assertEqual(methods_in("用 scDblFinder 算双细胞"), ["scdblfinder"])
        self.assertEqual(choice_in("3"), ["scrublet", "scdblfinder"])
        self.assertEqual(choice_in("both"), ["scrublet", "scdblfinder"])
        self.assertEqual(choice_in("1"), ["scrublet"])
        self.assertIsNone(choice_in("cdx4 的表达"))


class CueTests(unittest.TestCase):
    def test_bilingual(self):
        from zmap_annotate import wants_annotation

        for text in ("用 ZMAP 注释这份数据", "annotate my data with ZMAP", "label transfer", "预测这份数据的细胞类型"):
            self.assertTrue(wants_annotation(text), text)
        for text in ("cdx4 在 ZMAP 里哪里表达", "ZMAP_CellType 有多少种", "每个 ZMAP_CellType_predicted 的 marker 基因"):
            self.assertFalse(wants_annotation(text), text)


if __name__ == "__main__":
    unittest.main()
