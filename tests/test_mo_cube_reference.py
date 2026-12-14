"""
tests/test_mo_cube_reference.py
Verifies MoldenParser + BasisSetEngine against ORCA reference .cube files
for def2-TZVP (SPDF), def2-QZVP (SPDFG, including g-shells), and unrestricted
triplet CH2 (alpha and beta orbitals).
"""

import os
import sys
import unittest

try:
    import numpy as np
except ImportError:
    np = None

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness  # noqa: E402

P = gui_harness.load_isolated("parser")
E = gui_harness.load_isolated("mo_engine")
V = gui_harness.load_isolated("vis")

SAMPLES = os.path.join(os.path.dirname(__file__), "sample_outputs")
BOHR_TO_ANG = 0.529177249

CASES = [
    ("h2co_tzvp.molden.input", "h2co_tzvp_cubes/h2co_tzvp_mo7.cube", "7_restricted"),
    ("h2co_tzvp.molden.input", "h2co_tzvp_cubes/h2co_tzvp_mo8.cube", "8_restricted"),
    ("h2co_tzvp.molden.input", "h2co_tzvp_cubes/h2co_tzvp_mo40.cube", "40_restricted"),
    ("h2co_tzvp.molden.input", "h2co_tzvp_cubes/h2co_tzvp_mo73.cube", "73_restricted"),
    ("h2o_qzvp.molden.input", "h2o_qzvp_cubes/h2o_qzvp_mo4.cube", "4_restricted"),
    ("h2o_qzvp.molden.input", "h2o_qzvp_cubes/h2o_qzvp_mo5.cube", "5_restricted"),
    ("h2o_qzvp.molden.input", "h2o_qzvp_cubes/h2o_qzvp_mo40.cube", "40_restricted"),
    ("h2o_qzvp.molden.input", "h2o_qzvp_cubes/h2o_qzvp_mo80.cube", "80_restricted"),
    ("h2o_qzvp.molden.input", "h2o_qzvp_cubes/h2o_qzvp_mo110.cube", "110_restricted"),
    ("ch2_triplet_tzvp.molden.input", "ch2_triplet_tzvp_cubes/ch2_triplet_tzvp_a4.cube", "4_alpha"),
    ("ch2_triplet_tzvp.molden.input", "ch2_triplet_tzvp_cubes/ch2_triplet_tzvp_b2.cube", "2_beta"),
    ("ch2_triplet_tzvp.molden.input", "ch2_triplet_tzvp_cubes/ch2_triplet_tzvp_b3.cube", "3_beta"),
    ("nh3_qzvp.molden.input", "nh3_qzvp_cubes/nh3_qzvp_mo4.cube", "4_restricted"),
    ("nh3_qzvp.molden.input", "nh3_qzvp_cubes/nh3_qzvp_mo30.cube", "30_restricted"),
    ("nh3_qzvp.molden.input", "nh3_qzvp_cubes/nh3_qzvp_mo60.cube", "60_restricted"),
    ("nh3_qzvp.molden.input", "nh3_qzvp_cubes/nh3_qzvp_mo90.cube", "90_restricted"),
    ("nh3_qzvp.molden.input", "nh3_qzvp_cubes/nh3_qzvp_mo120.cube", "120_restricted"),
    ("nh3_qzvp.molden.input", "nh3_qzvp_cubes/nh3_qzvp_mo140.cube", "140_restricted"),
]


def _build_engine(data):
    clean = []
    for s in data["basis_set_shells"]:
        center_ang = np.array(s.get("origin", s.get("center", [0.0, 0.0, 0.0])))
        clean.append(
            {
                "type": s.get("l", s.get("type", 0)),
                "cartesian": s.get("l", 0) >= 2 and not s.get("pure", True),
                "center": center_ang / BOHR_TO_ANG,
                "exps": np.array(s["exps"]),
                "coeffs": np.array(s["coeffs"]),
            }
        )
    return E.BasisSetEngine(clean)


@unittest.skipIf(np is None, "numpy not installed")
class TestMOCubeReference(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._parsed = {}
        cls._engines = {}
        for molden_name, _, _ in CASES:
            if molden_name in cls._parsed:
                continue
            path = os.path.join(SAMPLES, molden_name)
            with open(path, encoding="utf-8") as fh:
                text = fh.read()
            parser = P.MoldenParser()
            parser.load_from_memory(text, path)
            cls._parsed[molden_name] = parser.data
            cls._engines[molden_name] = _build_engine(parser.data)

    def test_evaluated_orbitals_match_reference_cubes(self):
        for molden_name, cube_rel, orb_key in CASES:
            with self.subTest(cube=cube_rel, orbital=orb_key):
                data = self._parsed[molden_name]
                eng = self._engines[molden_name]
                cube = V.CubeVisualizer._parse_cube(
                    None, os.path.join(SAMPLES, cube_rel)
                )
                mo_list = data["mo_coeffs"][orb_key]["coeffs"]
                mo_dict = {idx: item["coeff"] for idx, item in enumerate(mo_list)}

                dims = cube["dims"]
                origin = np.array(cube["origin"])
                vecs = np.array(cube["vectors"])
                gi, gj, gk = np.meshgrid(
                    np.arange(dims[0]),
                    np.arange(dims[1]),
                    np.arange(dims[2]),
                    indexing="ij",
                )
                pts = (
                    origin
                    + gi[..., None] * vecs[0]
                    + gj[..., None] * vecs[1]
                    + gk[..., None] * vecs[2]
                )
                vals = eng.evaluate_mo_on_grid(0, pts.reshape(-1, 3), mo_dict)
                ref = cube["data"]

                cos = float(
                    np.sum(vals * ref)
                    / (np.linalg.norm(vals) * np.linalg.norm(ref))
                )
                max_diff = float(np.max(np.abs(np.abs(vals) - np.abs(ref))))
                self.assertGreater(cos, 0.9999)
                self.assertLess(max_diff, 5e-4)


if __name__ == "__main__":
    unittest.main()
