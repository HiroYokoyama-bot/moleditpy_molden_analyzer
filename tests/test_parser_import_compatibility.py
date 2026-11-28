"""Exercise the Molden parser import in a fresh interpreter without the test Qt stubs.

Restored from the ORCA Result Analyzer's test of the same name: parser.py
imports only the standard library, and it must stay that way (and stay
Python 3.9 compatible) because the CLI loads it without a QApplication.
"""

from pathlib import Path
import subprocess
import sys


def test_parser_import_and_parse_in_fresh_interpreter():
    """parser.py must import and parse coordinates on its own."""
    parser_path = (
        Path(__file__).resolve().parents[1] / "molden_analyzer" / "parser.py"
    )
    script = """
import runpy
import sys

parser = runpy.run_path(sys.argv[1])["MoldenParser"]()
parser.load_from_memory(
    "[Molden Format]\\n[Atoms] (AU)\\nH 1 1 0.0 0.0 1.4\\n", "fresh.molden"
)
assert parser.data["atoms"] == ["H"]
assert abs(parser.data["coords"][0][2] - 1.4 * 0.529177210903) < 1e-12
assert parser.data["charge"] is None and parser.data["mult"] is None
"""
    result = subprocess.run(
        [sys.executable, "-c", script, str(parser_path)],
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr
