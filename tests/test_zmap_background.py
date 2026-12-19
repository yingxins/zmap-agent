"""C4 submissions run on a worker thread (zmap_dialog.submit_in_background); the page polls /status."""

import threading
import time
import unittest

import zmap_dialog


class BackgroundSubmitTests(unittest.TestCase):
    def dialog(self, outcome):
        dialog = zmap_dialog.Dialog()
        dialog.plan = ("tok", {}, "bat-" + "0" * 24)
        release = threading.Event()

        def submit(token):
            release.wait(5)
            if isinstance(outcome, Exception):
                raise outcome
            return outcome

        dialog.submit = submit
        return dialog, release

    def wait_done(self, dialog, run_id):
        for _ in range(100):
            if dialog.background.get(run_id, {}).get("state") == "done":
                return
            time.sleep(0.02)
        self.fail("the background submission did not finish")

    def test_submit_returns_at_once_and_reports_later(self):
        run_id = "bat-" + "0" * 24
        dialog, release = self.dialog({"message": "submitted", "run_id": run_id})
        status, reply = zmap_dialog.submit_in_background(dialog, "tok")
        self.assertEqual(status, 200)
        self.assertTrue(reply["submitting"])
        self.assertEqual(reply["run_id"], run_id)
        # while it runs: the status says so, and another conversation is not blocked
        status, reply = zmap_dialog.background_reply(dialog, run_id)
        self.assertTrue(reply["submitting"])
        other = zmap_dialog.Dialog()
        self.assertTrue(other.lock.acquire(timeout=0.1))
        other.lock.release()
        release.set()
        self.wait_done(dialog, run_id)
        status, reply = zmap_dialog.background_reply(dialog, run_id)
        self.assertEqual((status, reply["message"]), (200, "submitted"))
        self.assertIsNone(zmap_dialog.background_reply(dialog, run_id))      # shown once

    def test_errors_come_back_as_replies(self):
        run_id = "bat-" + "0" * 24
        dialog, release = self.dialog(zmap_dialog.C4Error("ssh failed"))
        zmap_dialog.submit_in_background(dialog, "tok")
        release.set()
        self.wait_done(dialog, run_id)
        status, reply = zmap_dialog.background_reply(dialog, run_id)
        self.assertEqual(status, 502)
        self.assertIn("ssh failed", reply["message"])

    def test_wrong_token(self):
        dialog, _ = self.dialog({"message": "x"})
        status, reply = zmap_dialog.submit_in_background(dialog, "other")
        self.assertNotIn("submitting", reply)
        self.assertEqual(dialog.background, {})


if __name__ == "__main__":
    unittest.main()
