"""Confirm that dropping the large derived table does not weaken replay."""

import hashlib
import tempfile
import unittest
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from unittest.mock import patch

import replay


class LocatorCheck(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.folder = Path(temp.name)
        (self.folder / "small.tsv").write_bytes(b"one")
        self.tables = {"small.tsv": "one", replay.LOCATORS: "two"}
        digest = patch.object(replay, "LOCATOR_SHA256", hashlib.sha256(b"two").hexdigest())
        digest.start()
        self.addCleanup(digest.stop)
        self.enterContext(redirect_stdout(StringIO()))

    def test_is_computed_and_checked_even_if_not_stored(self):
        replay.check(self.tables, self.folder, True)
        with self.assertRaisesRegex(ValueError, replay.LOCATORS):
            replay.check({"small.tsv": "one"}, self.folder, True)
        with self.assertRaisesRegex(ValueError, replay.LOCATORS):
            replay.check({replay.LOCATORS: "changed"}, self.folder, False)

    def test_present_copy_is_also_checked(self):
        (self.folder / replay.LOCATORS).write_bytes(b"corrupt")
        with self.assertRaisesRegex(ValueError, replay.LOCATORS):
            replay.check(self.tables, self.folder, True)

    def test_other_tables_still_required(self):
        replay.check({"small.tsv": "one"}, self.folder, False)
        with self.assertRaisesRegex(ValueError, "small.tsv"):
            replay.check({replay.LOCATORS: "two"}, self.folder, True)
        with self.assertRaisesRegex(ValueError, "extra.tsv"):
            replay.check({"extra.tsv": ""}, self.folder, False)
