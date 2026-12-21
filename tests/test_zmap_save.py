"""Computed files wait for 「保存」 before they join the uploads, and the × in the list deletes an upload."""

import base64
import io
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import h5py
import numpy as np

import zmap_uploads as uploads
from zmap_dialog import save_answer

ROOT = Path(__file__).resolve().parent.parent
MERFISH = next(ROOT.glob("uploads/4d90cbd1992223be10f130837beeae99/*.h5ad"), None)


class AnswerTests(unittest.TestCase):
    def test_answers(self):
        for text in ("保存", "好，保存", "save", "Save it.", "keep it"):
            self.assertEqual(save_answer(text), "yes", text)
        for text in ("不保存", "不用保存", "丢掉", "don't save", "discard it", "no, don't save it"):
            self.assertEqual(save_answer(text), "no", text)
        for text in ("保存到原文件", "Can you save in current dataset instead of creating a new h5ad?",
                     "save it into the original file", "overwrite the original"):
            self.assertEqual(save_answer(text), "into", text)
        for text in ("效果好吗", "保存的文件在哪", "评估批次效应"):
            self.assertIsNone(save_answer(text), text)


class FolderTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.root)

    def make(self, pending):
        upload_id = "ab" * 16
        folder = (self.root / uploads.PENDING / upload_id) if pending else (self.root / upload_id)
        folder.mkdir(parents=True)
        (folder / "x__embedding.h5ad").write_bytes(b"x")
        return upload_id

    def test_pending_is_usable_but_not_listed(self):
        upload_id = self.make(pending=True)
        self.assertEqual(uploads.saved_dataset(self.root, upload_id).name, "x__embedding.h5ad")
        self.assertEqual(uploads.list_saved_datasets(self.root), [])
        uploads.keep_pending(self.root, upload_id)
        self.assertEqual([d["upload_id"] for d in uploads.list_saved_datasets(self.root)], [upload_id])
        with self.assertRaises(uploads.UploadError):
            uploads.keep_pending(self.root, upload_id)

    def test_replace_original(self):
        original = "cd" * 16
        (self.root / original).mkdir()
        (self.root / original / "orig.h5ad").write_bytes(b"old")
        result = self.make(pending=True)
        path, kept = uploads.replace_original(self.root, result, original)
        self.assertEqual(path, self.root / original / "orig.h5ad")
        self.assertEqual(path.read_bytes(), b"x")                  # the result, under the original's name
        self.assertEqual(kept.read_bytes(), b"old")                # the previous version kept aside
        self.assertFalse((self.root / uploads.PENDING / result).exists())
        self.assertEqual([d["upload_id"] for d in uploads.list_saved_datasets(self.root)], [original])

    def test_drop_and_delete(self):
        upload_id = self.make(pending=True)
        uploads.drop_pending(self.root, upload_id)
        with self.assertRaises(uploads.UploadError):
            uploads.saved_dataset(self.root, upload_id)
        upload_id = self.make(pending=False)
        self.assertEqual(uploads.delete_dataset(self.root, upload_id), "x__embedding.h5ad")
        self.assertFalse((self.root / upload_id).exists())
        with self.assertRaises(uploads.UploadError):
            uploads.delete_dataset(self.root, "../" + upload_id)


@unittest.skipUnless(MERFISH and MERFISH.is_file(), "needs the MERFISH Harmony upload")
class EmbeddingReplyTests(unittest.TestCase):
    def test_result_waits_for_save(self):
        import zmap_dialog
        from zmap_h5ad import child, frame_info, frame_values
        from zmap_metadata import visible_value

        with h5py.File(MERFISH, "r") as dataset:
            obs = child(dataset, "obs")
            n, index, _ = frame_info(obs)
            ids = [visible_value(v) for v in frame_values(obs, index, slice(0, n))]
            pca = dataset["obsm/X_pca"][()][:, :30]
        buffer = io.BytesIO()
        np.savez(buffer, cell_ids=np.array(ids), obsm__X_pca_harmony_theta2_lambda1=pca + 1, obsm__X_umap_harmony_theta2_lambda1=pca[:, :2])
        grid = [{"n_neighbors": 15, "n_pcs": 30, "min_dist": 0.5, "harmony_key": "X_pca_harmony_theta2_lambda1",
                 "umap_key": "X_umap_harmony_theta2_lambda1", "harmony": {"batch_key": "batch", "theta": 2, "lambda": 1,
                                                           "sigma": 0.1, "max_iter": 10}}]
        data = {"embedding_npz_b64": base64.b64encode(buffer.getvalue()).decode(), "run_id": "emb-test",
                "embedding_params": {"grid": grid, "pca_source": "X_pca", "steps": []}}
        root = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, root)
        with patch.object(zmap_dialog, "UPLOADS", root):
            dialog = zmap_dialog.Dialog()
            dialog.annotations["emb-test"] = {"path": MERFISH, "file": {"name": MERFISH.name}}
            reply = dialog.embedding_reply(data, "emb-test")
        self.assertIn("要保存这个结果吗", reply["message"])
        self.assertIn("新增 obsm：X_pca_harmony_theta2_lambda1、X_umap_harmony_theta2_lambda1", reply["message"])
        self.assertEqual(uploads.list_saved_datasets(root), [])           # not in the list until 「保存」
        self.assertTrue(uploads.is_pending(root, dialog.pending_save["upload_id"]))
        name = dialog.pending_save["name"]
        self.assertTrue(name.endswith("_raw_nolog__harmony.h5ad"), name)   # one suffix, not __embedding__…
        self.assertEqual([o["label"] for o in reply["plot_options"]][0], "校正前后对比")


if __name__ == "__main__":
    unittest.main()
