"""Threshold filtering writes a correct new H5AD and never touches the original.

The writer uses only h5py/numpy; when anndata is installed these tests read the result back with anndata and
compare every element with anndata's own subsetting of the same file.
"""

import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import numpy as np

from zmap_filter import FilterError, apply_threshold, subset_h5ad, threshold_mask

try:
    import anndata as ad
    import pandas as pd
    from scipy import sparse
except ImportError:          # the agent itself does not need these; only this cross-check does
    ad = None


def toy(path):
    rng = np.random.default_rng(0)
    n_obs, n_var = 30, 12
    X = rng.poisson(2, size=(n_obs, n_var)).astype(np.float32)
    obs = pd.DataFrame({
        "n_genes": rng.integers(100, 1000, n_obs),
        "pct_counts_mt": np.where(np.arange(n_obs) == 5, np.nan, rng.random(n_obs) * 10),
        "condition": pd.Categorical(rng.choice(["WT", "RA"], n_obs)),
        "flag": pd.array(rng.choice([True, False], n_obs), dtype="boolean"),
        "maybe": pd.array([None if i % 7 == 0 else i for i in range(n_obs)], dtype="Int64"),
        "note": [f"cell note {i}" for i in range(n_obs)],
    }, index=[f"cell{i}" for i in range(n_obs)])
    var = pd.DataFrame({"mean": rng.random(n_var), "highly_variable": rng.choice([True, False], n_var),
                        "gene_id": [f"ENSDARG{i:05d}" for i in range(n_var)]}, index=[f"gene{i}" for i in range(n_var)])
    adata = ad.AnnData(X=X, obs=obs, var=var)
    adata.layers["counts"] = sparse.csr_matrix(X)
    adata.layers["counts_csc"] = sparse.csc_matrix(X * 2)
    adata.obsm["X_umap"] = rng.random((n_obs, 2))
    adata.obsm["meta"] = pd.DataFrame({"score": rng.random(n_obs)}, index=obs.index)
    adata.obsp["distances"] = sparse.random(n_obs, n_obs, density=0.2, format="csr", random_state=1)
    adata.varm["PCs"] = rng.random((n_var, 3))
    adata.varp["corr"] = rng.random((n_var, n_var))
    adata.uns["note"] = {"text": "keep me", "values": np.arange(3)}
    adata.raw = adata.copy()
    adata.write_h5ad(path)
    return adata


def assert_same(test, ours, theirs):
    test.assertEqual(ours.shape, theirs.shape)
    np.testing.assert_array_equal(np.asarray(ours.X), np.asarray(theirs.X))
    for frame in ("obs", "var"):
        pd.testing.assert_frame_equal(getattr(ours, frame), getattr(theirs, frame), check_categorical=False)
    dense = lambda m: m.toarray() if sparse.issparse(m) else np.asarray(m)
    for key in theirs.layers:
        if key is None:          # newer anndata lists X itself under layers[None]
            continue
        np.testing.assert_array_equal(dense(ours.layers[key]), dense(theirs.layers[key]))
        test.assertEqual(type(ours.layers[key]), type(theirs.layers[key]), f"layer {key} keeps its sparse format")
    np.testing.assert_array_equal(ours.obsm["X_umap"], theirs.obsm["X_umap"])
    pd.testing.assert_frame_equal(ours.obsm["meta"], theirs.obsm["meta"])
    np.testing.assert_array_equal(ours.obsp["distances"].toarray(), theirs.obsp["distances"].toarray())
    np.testing.assert_array_equal(ours.varm["PCs"], theirs.varm["PCs"])
    np.testing.assert_array_equal(np.asarray(ours.varp["corr"]), np.asarray(theirs.varp["corr"]))
    test.assertEqual(ours.raw.shape, theirs.raw.shape)
    np.testing.assert_array_equal(np.asarray(ours.raw.X), np.asarray(theirs.raw.X))
    test.assertEqual(ours.uns["note"]["text"], "keep me")


@unittest.skipIf(ad is None, "anndata/pandas/scipy not installed: cross-check skipped")
class AgreesWithAnnData(unittest.TestCase):
    """File against file: anndata's own subset, written and read back, is the reference."""

    def reference(self, view):
        path = self.dir / "reference.h5ad"
        view.copy().write_h5ad(path)
        return ad.read_h5ad(path)

    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.dir = Path(directory.name)
        self.source = self.dir / "toy.h5ad"
        self.adata = toy(self.source)

    def test_filter_cells(self):
        keep = threshold_mask(self.adata.obs["n_genes"].to_numpy(float), "ge", 400)
        subset_h5ad(self.source, self.dir / "out.h5ad", "obs", keep, {"rule": "n_genes ≥ 400"})
        assert_same(self, ad.read_h5ad(self.dir / "out.h5ad"), self.reference(self.adata[keep]))

    def test_filter_genes(self):
        keep = threshold_mask(self.adata.var["mean"].to_numpy(float), "gt", 0.4)
        subset_h5ad(self.source, self.dir / "out.h5ad", "var", keep, {"rule": "mean > 0.4"})
        ours = ad.read_h5ad(self.dir / "out.h5ad")
        assert_same(self, ours, self.reference(self.adata[:, keep]))
        self.assertEqual(ours.raw.shape[1], self.adata.shape[1], "raw keeps every gene")

    def test_missing_values_are_removed(self):
        keep = threshold_mask(self.adata.obs["pct_counts_mt"].to_numpy(float), "le", 100)
        self.assertFalse(keep[5])
        self.assertEqual(int(keep.sum()), self.adata.n_obs - 1)


class ThresholdUploadTests(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        upload = self.root / ("a" * 32)
        upload.mkdir()
        self.source = upload / "toy.h5ad"
        with h5py.File(self.source, "w") as f:
            f.attrs["encoding-type"], f.attrs["encoding-version"] = "anndata", "0.1.0"
            obs = f.create_group("obs")
            obs.attrs.update({"encoding-type": "dataframe", "encoding-version": "0.2.0", "_index": "_index"})
            obs.attrs.create("column-order", ["n_genes"], dtype=h5py.string_dtype())
            obs.create_dataset("_index", data=np.array([f"c{i}" for i in range(10)], dtype=object), dtype=h5py.string_dtype())
            obs.create_dataset("n_genes", data=np.arange(10) * 100)
            var = f.create_group("var")
            var.attrs.update({"encoding-type": "dataframe", "encoding-version": "0.2.0", "_index": "_index"})
            var.attrs.create("column-order", np.array([], dtype=object), dtype=h5py.string_dtype())
            var.create_dataset("_index", data=np.array(["g0", "g1"], dtype=object), dtype=h5py.string_dtype())
            f.create_dataset("X", data=np.arange(20, dtype=np.float32).reshape(10, 2))
        self.before = self.source.read_bytes()

    def test_new_upload_and_history(self):
        result = apply_threshold(self.root, "a" * 32, "obs", "n_genes", "ge", 300)
        self.assertEqual((result["kept"], result["removed"]), (7, 3))
        self.assertEqual(self.source.read_bytes(), self.before, "the original file is untouched")
        new = self.root / result["upload_id"] / result["name"]
        self.assertEqual(result["name"], "toy__n_genes_ge_300.h5ad")
        with h5py.File(new) as f:
            self.assertEqual(f["X"].shape, (7, 2))
            np.testing.assert_array_equal(f["X"][0], [6, 7])
            history = [json.loads(v) for v in f["uns/zmap_filter_history"].asstr()[...]]
        self.assertEqual(history[0]["keep"], "n_genes ≥ 300")
        again = apply_threshold(self.root, result["upload_id"], "obs", "n_genes", "le", 800)
        with h5py.File(self.root / again["upload_id"] / again["name"]) as f:
            self.assertEqual(len(f["uns/zmap_filter_history"]), 2, "history accumulates across filters")
            self.assertEqual(f["X"].shape, (6, 2))

    def test_refuses_empty_or_unchanged_results(self):
        with self.assertRaisesRegex(FilterError, "全部"):
            apply_threshold(self.root, "a" * 32, "obs", "n_genes", "gt", 10_000)
        with self.assertRaisesRegex(FilterError, "不会去掉"):
            apply_threshold(self.root, "a" * 32, "obs", "n_genes", "ge", 0)
        with self.assertRaisesRegex(FilterError, "没有"):
            apply_threshold(self.root, "a" * 32, "obs", "nope", "ge", 1)
        with self.assertRaisesRegex(FilterError, "有限"):
            apply_threshold(self.root, "a" * 32, "obs", "n_genes", "ge", float("nan"))



REGISTRY = Path(__file__).resolve().parent.parent / "registry" / "derived" / "genes.GRCz11.Ensembl99.tsv.gz"


@unittest.skipUnless(REGISTRY.is_file(), "needs registry/derived (copied with the project data)")
class EndpointTests(ThresholdUploadTests):
    """The page's 「按阈值另存」 button: POST /filter through the real local server."""

    def post(self, path, payload):
        import threading
        from http.client import HTTPConnection
        from unittest.mock import patch

        import zmap_dialog

        with patch.object(zmap_dialog, "UPLOADS", self.root):
            server = zmap_dialog.DialogServer(0)
            thread = threading.Thread(target=server.serve_forever, daemon=True)
            thread.start()
            try:
                connection = HTTPConnection("127.0.0.1", server.server_port, timeout=30)
                connection.request("POST", path, body=json.dumps(payload).encode(), headers={
                    "X-ZMAP-Session": server.session_key, "Content-Type": "application/json"})
                response = connection.getresponse()
                return response.status, json.loads(response.read())
            finally:
                server.shutdown()
                server.server_close()

    def test_filter_endpoint(self):
        status, reply = self.post("/filter", {"upload_id": "a" * 32, "table": "obs", "column": "n_genes", "op": "ge",
                                              "threshold": 300})
        self.assertEqual(status, 200)
        self.assertIn("保留 7 / 10 个细胞", reply["message"])
        self.assertIn("原文件 toy.h5ad 没有改动", reply["message"])
        self.assertTrue((self.root / reply["dataset_context"]["upload_id"] / "toy__n_genes_ge_300.h5ad").is_file())
        self.assertEqual(self.source.read_bytes(), self.before)

    def test_filter_endpoint_rejects_bad_requests(self):
        for payload in ({"upload_id": "a" * 32, "table": "obs", "column": "n_genes", "op": "ge"},
                        {"upload_id": "a" * 32, "table": "obs", "column": "n_genes", "op": "drop", "threshold": 1},
                        {"upload_id": "../x", "table": "obs", "column": "n_genes", "op": "ge", "threshold": 1},
                        {"upload_id": "a" * 32, "table": "uns", "column": "n_genes", "op": "ge", "threshold": 1}):
            with self.subTest(payload=payload):
                status, reply = self.post("/filter", payload)
                self.assertEqual(status, 400)
        self.assertEqual(self.source.read_bytes(), self.before)


if __name__ == "__main__":
    unittest.main()
