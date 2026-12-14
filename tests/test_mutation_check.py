from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

from scripts.mutation_check import Mutant, apply_mutant, copy_checkout, run_mutant, verify_unmutated_tests_pass


class MutationHarnessTests(unittest.TestCase):
    def test_mutation_fails_a_test_in_a_copied_checkout(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "source"
            (source / "scripts").mkdir(parents=True)
            (source / "tests").mkdir()
            (source / "scripts" / "value.py").write_text("VALUE = 1\n")
            (source / "tests" / "test_value.py").write_text(
                "import unittest\nfrom scripts.value import VALUE\n"
                "class ValueTest(unittest.TestCase):\n"
                "    def test_value(self):\n        self.assertEqual(VALUE, 1)\n"
            )
            mutant = Mutant("value-change", "scripts/value.py", "VALUE = 1", "VALUE = 2", "fixture")
            result = run_mutant(source, mutant, Path(sys.executable), ["-m", "unittest", "discover", "-s", "tests"])
        self.assertEqual(result.status, "killed")
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(result.failed_tests, ["FAIL: test_value (test_value.ValueTest.test_value)"])

    def test_tests_failing_without_a_mutation_stop_the_check(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            source = Path(temporary)
            (source / "tests").mkdir()
            (source / "tests" / "test_value.py").write_text("import missing_dependency\n")
            with self.assertRaisesRegex(RuntimeError, "missing_dependency"):
                verify_unmutated_tests_pass(
                    source, Path(sys.executable), ["-m", "unittest", "discover", "-s", "tests"]
                )

    def test_replacement_requires_one_exact_match(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            checkout = Path(temporary)
            source = checkout / "module.py"
            source.write_text("value = 1\nvalue = 1\n")
            mutant = Mutant("duplicate", "module.py", "value = 1", "value = 2", "fixture")
            with self.assertRaisesRegex(ValueError, "found 2"):
                apply_mutant(checkout, mutant)

    def test_checkout_copy_omits_raw_data_and_virtual_environment(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "source"
            destination = root / "copy"
            (source / "data" / "raw").mkdir(parents=True)
            (source / ".venv").mkdir()
            (source / "data" / "raw" / "large.laz").write_text("raw")
            (source / ".venv" / "python").write_text("environment")
            (source / "module.py").write_text("code")
            copy_checkout(source, destination)
            self.assertFalse((destination / "data" / "raw").exists())
            self.assertFalse((destination / ".venv").exists())
            self.assertTrue((destination / "module.py").exists())


if __name__ == "__main__":
    unittest.main()
