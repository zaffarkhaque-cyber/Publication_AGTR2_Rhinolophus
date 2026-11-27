#!/usr/bin/env python3
"""
test_github_package.py - prove that the redaction in make_github_package.py survives being packaged.

WHY THIS TEST EXISTS

make_github_package.py strips home directories out of every text file it copies into the upload
folder. One of the files it copies is itself. Its patterns were once written out whole, and one of
them matched the text of another, so the published copy was rewritten into expressions that still
imported, still ran, and matched nothing. Three of the four patterns were dead in five published
copies. Nothing announced it: the leak check uses the same patterns, so the run reported
"local paths still present in: none" exactly as it does when the file is clean.

A test that only checks scrub() on sample strings would have passed throughout. The test that
catches it is the last one here: package the script, load the PACKAGED copy, and ask that copy to
redact. That is the artefact that gets published, so that is the artefact under test.

    python test_github_package.py              test the copy beside this file
    python test_github_package.py -v
"""
import importlib.util
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
TARGET = os.path.join(HERE, "make_github_package.py")

# One example of every shape of home directory the tools in this project write. Deliberately not
# this machine's: a test that only catches the current username stops working on another machine.
#
# ASSEMBLED FROM PIECES, for the same reason make_github_package.py assembles its patterns. This
# file is a .py beside the script, so packaging copies and scrubs it too. Written out whole, these
# samples would arrive in the published copy as "<PATH>/analysis", and the test would then be
# checking that the scrubber removes a string that is already the placeholder - green, and
# worthless. test_7 holds this file to the same standard it holds the script to.
_USER = "someuser"
_U, _H = "Users", "home"
SAMPLES = {
    "WSL home":            "/" + _H + "/" + _USER + "/analysis/run.log",
    "Windows from WSL":    "/mnt/c/" + _U + "/" + _USER + "/OneDrive/Desktop/x",
    "macOS home":          "/" + _U + "/" + _USER + "/analysis",
    "Windows native":      "C:\\" + _U + "\\" + _USER + "\\analysis",
}


def load(path, name):
    """Import a module from a path. Import-time failure is returned, not raised, so the test that
    cares can report it as a failure with a readable message rather than a traceback at collection."""
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(mod)
    except SystemExit as e:
        return None, str(e)
    except Exception as e:                                   # noqa: BLE001 - reported, not swallowed
        return None, "%s: %s" % (type(e).__name__, e)
    return mod, None


class TestRedaction(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        if not os.path.exists(TARGET):
            raise unittest.SkipTest("no make_github_package.py beside this test")
        cls.mod, cls.err = load(TARGET, "mgp_under_test")

    def test_1_imports(self):
        """It loads at all. A file whose own patterns match its own text now refuses to load."""
        self.assertIsNone(self.err, "make_github_package.py did not load:\n%s" % self.err)

    def test_2_scrub_removes_every_shape(self):
        """The substitution itself: each shape of home directory is replaced."""
        self.assertIsNone(self.err, self.err)
        for label, sample in SAMPLES.items():
            with self.subTest(shape=label):
                out = self.mod.scrub("path was %s here" % sample)
                self.assertNotIn("someuser", out,
                                 "%s survived scrub(): %r" % (label, out))
                self.assertIn("<PATH>", out, "%s was removed but not marked: %r" % (label, out))

    def test_3_leak_check_detects_every_shape(self):
        """The HOMES patterns are also what the leak check at the end of a run uses. If they stop
        matching, the run reports a clean package whether or not it is one."""
        self.assertIsNone(self.err, self.err)
        for label, sample in SAMPLES.items():
            with self.subTest(shape=label):
                hit = [rx for rx in self.mod.HOMES if rx.search(sample)]
                self.assertTrue(hit, "no pattern in HOMES detects a %s (%s)" % (label, sample))

    def test_4_source_is_self_scrub_proof(self):
        """scrub() must not alter this script's own source.

        This is the property that was violated. It is stated directly so the failure message names
        the cause rather than a downstream symptom."""
        self.assertIsNone(self.err, self.err)
        with open(TARGET, encoding="utf-8") as fh:
            src = fh.read()
        for rx in self.mod.HOMES:
            m = rx.search(src)
            self.assertIsNone(
                m, "make_github_package.py contains %r, which its own pattern %r matches. "
                   "Packaging would rewrite that pattern."
                   % (m.group(0) if m else "", rx.pattern))
        self.assertEqual(self.mod.scrub(src), src,
                         "scrub() alters make_github_package.py's own source")

    def test_5_the_PACKAGED_copy_still_redacts(self):
        """The decisive one. Package the script as a run would, then make the packaged copy do the
        job. Tests 2 and 3 passed throughout the period when every published copy was disarmed."""
        self.assertIsNone(self.err, self.err)
        with open(TARGET, encoding="utf-8") as fh:
            src = fh.read()
        packaged = self.mod.scrub(src)

        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "make_github_package.py")
            with open(p, "w", encoding="utf-8", newline="\n") as fh:
                fh.write(packaged)

            mod2, err = load(p, "mgp_packaged")
            self.assertIsNone(err, "the packaged copy does not load:\n%s" % err)

            for label, sample in SAMPLES.items():
                with self.subTest(shape=label):
                    self.assertTrue(
                        [rx for rx in mod2.HOMES if rx.search(sample)],
                        "the PACKAGED copy no longer detects a %s (%s). It would publish it."
                        % (label, sample))
                    out = mod2.scrub("path was %s here" % sample)
                    self.assertNotIn("someuser", out,
                                     "the PACKAGED copy does not redact a %s" % label)

    def test_6_scrubbing_is_idempotent(self):
        """Scrubbing twice changes nothing the second time - so re-packaging an already packaged
        folder cannot degrade it further."""
        self.assertIsNone(self.err, self.err)
        once = self.mod.scrub("see %s and %s" % (SAMPLES["WSL home"], SAMPLES["Windows from WSL"]))
        self.assertEqual(self.mod.scrub(once), once)

    def test_7_this_test_is_itself_self_scrub_proof(self):
        """This file is packaged alongside the script, so it is scrubbed too. If its samples were
        rewritten the suite would still pass while testing nothing."""
        self.assertIsNone(self.err, self.err)
        with open(os.path.abspath(__file__), encoding="utf-8") as fh:
            src = fh.read()
        for rx in self.mod.HOMES:
            m = rx.search(src)
            self.assertIsNone(
                m, "this test file contains %r, which %r matches; packaging would rewrite it"
                   % (m.group(0) if m else "", rx.pattern))


if __name__ == "__main__":
    print("testing: %s\n" % TARGET)
    unittest.main(verbosity=2 if "-v" in sys.argv else 1)
