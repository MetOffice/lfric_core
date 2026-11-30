##############################################################################
# (c) Crown copyright 2026 Met Office. All rights reserved.
# The file LICENCE, distributed with this code, contains details of the terms
# under which the code may be used.
##############################################################################
"""Exercise extraction with real preprocessors without invoking PSyclone."""

from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


BUILD = Path(__file__).resolve().parents[1]
ROOT = BUILD.parents[1]
SOURCE = """\
#ifndef TEST_VALUE
#error TEST_VALUE must be defined
#endif
module sample_mod
  implicit none
  integer, parameter :: value = TEST_VALUE
  character(*), parameter :: text = 'left' // 'right'
end module sample_mod
"""


class PreprocessingTest(unittest.TestCase):
    """Check output names and free-form source preservation."""

    def test_preprocessing(self):
        """Both cpp and Intel must write the exact requested target."""
        for compiler in ("gfortran", "ifx"):
            for preprocessor in ("cpp", "ifx"):
                with self.subTest(compiler=compiler, preprocessor=preprocessor):
                    if not shutil.which(compiler) or not shutil.which(preprocessor):
                        self.skipTest("Compiler or preprocessor is unavailable")
                    for kind in ("source", "intermediate", "algorithm"):
                        with self.subTest(kind=kind):
                            self.check_preprocessing(compiler, preprocessor, kind)

    def check_preprocessing(self, compiler, preprocessor, kind):
        """Run the actual make rule in an isolated source and working tree."""
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            source = directory / "source"
            working = directory / "working"
            source.mkdir()
            working.mkdir()
            suffix = "X90" if kind == "algorithm" else "F90"
            input_dir = working if kind == "intermediate" else source
            input_file = input_dir / "nested" / f"sample.{suffix}"
            input_file.parent.mkdir()
            input_file.write_text(SOURCE)
            target = working / "nested" / f"sample.{suffix.lower()}"
            makefile = (
                BUILD / "psyclone" / "psyclone_psykal.mk"
                if kind == "algorithm"
                else BUILD / "extract.mk"
            )
            fpp = shutil.which(preprocessor)
            result = subprocess.run(
                [
                    "make", "--no-print-directory", "-rR", "-f", str(makefile),
                    f"LFRIC_BUILD={BUILD}", f"CORE_ROOT_DIR={ROOT}",
                    f"SOURCE_DIR={source}", f"WORKING_DIR={working}",
                    f"FC={compiler}", f"FPP={fpp}",
                    "PRE_PROCESS_MACROS=TEST_VALUE=42", "SHELL=/bin/bash",
                    str(target),
                ],
                cwd=directory,
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertTrue(target.is_file(), result.stdout + result.stderr)
            output = target.read_text()
            self.assertIn("module sample_mod", output)
            self.assertIn("integer, parameter :: value = 42", output)
            self.assertIn("'left' // 'right'", output)
            self.assertNotIn("TEST_VALUE", output)
            self.assertNotIn("module sample_mod", result.stdout)
            self.assertFalse(list(directory.rglob("*.i90")))
            self.assertNotRegex(output, r"(?m)^#", "line markers must be suppressed")


if __name__ == "__main__":
    unittest.main()
