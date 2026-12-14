"""Focused regressions for units, periodic imaging, and mistaken replica/atom mappings."""
import csv
import json
import tempfile
import unittest
from itertools import product
from pathlib import Path

import MDAnalysis as mda
import numpy as np
from MDAnalysis.lib.mdamath import triclinic_vectors

from pair_contacts import checked_box, compare, minimum_image


class PairContactsTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.pdb = self.root / "pocket.pdb"
        self.pdb.write_text(
            "ATOM      1  OH  TYR A  64       0.500   0.000   0.000  1.00  0.00           O\n"
            "ATOM      2  HH  TYR A  64       8.500   0.000   0.000  1.00  0.00           H\n"
            "HETATM    3  C1  LIG L 200       9.800   0.000   0.000  1.00  0.00           C\n"
            "HETATM    4  H1  LIG L 200       0.600   0.000   0.000  1.00  0.00           H\nEND\n",
            encoding="ascii")
        self.runs = []
        for name in ("A", "B"):
            self.runs.append(dict(ligand=name, replica=1, topology="pocket.pdb", trajectory=name+".xtc",
                                  residue_selection="resid 64", ligand_selection="resname LIG",
                                  residue_label="Tyr64"))
        self.manifest = self.root / "inputs.json"
        self.out = self.root / "result"

    def trajectory(self, run, positions):
        u = mda.Universe(self.pdb)
        self.addCleanup(u.trajectory.close)
        with mda.Writer(str(self.root / run["trajectory"]), n_atoms=len(u.atoms)) as writer:
            for j, x in enumerate(positions):
                xyz = u.atoms.positions
                xyz[2, 0] = x
                u.atoms.positions = xyz
                u.dimensions = [10,10,10,90,90,90]
                u.trajectory.ts.time = 20*j
                writer.write(u.atoms)

    def compare(self):
        self.manifest.write_text(json.dumps(dict(schema_version=1, title="Test",
                                                 cutoffs_A=[0.5,1,2.1], runs=self.runs)))
        compare(self.manifest, self.out)

    def rows(self, filename):
        with (self.out / filename).open() as f:
            return list(csv.DictReader(f))

    def test_real_xtc_units_heavy_atoms_and_imaged_frame(self):
        self.trajectory(self.runs[0], [9.8, 2.5])
        self.trajectory(self.runs[1], [3.5, 4.5])
        self.compare()
        values = self.rows("distances.csv")
        np.testing.assert_allclose([float(r["distance"]) for r in values], [.7, 2, 3, 4], atol=1e-5)
        np.testing.assert_allclose([float(r["ns"]) for r in values], [0, .02, 0, .02], atol=1e-7)
        self.assertEqual({r["proteinAtom"] for r in values}, {"OH"})
        self.assertEqual({r["ligandAtom"] for r in values}, {"C1"})
        self.assertEqual([int(r["hits"]) for r in self.rows("occupancies.csv")], [0,1,2,0,0,0])
        closest = next(r for r in self.rows("frames.csv") if r["drug"] == "A" and r["example"] == "closest")
        structure = mda.Universe(self.out/closest["pdb"])
        self.addCleanup(structure.trajectory.close)
        atoms = structure.atoms
        self.assertEqual(len(atoms), 2)
        self.assertAlmostEqual(np.linalg.norm(atoms.positions[1] - atoms.positions[0]), .7, places=3)
        self.assertTrue((self.out / "index.html").is_file())

    def test_duplicate_input_rolls_back(self):
        self.trajectory(self.runs[0], [9.8, 2.5])
        self.runs[1]["trajectory"] = self.runs[0]["trajectory"]
        with self.assertRaisesRegex(ValueError, "duplicate"):
            self.compare()
        self.assertFalse(self.out.exists())

    def test_dcd_explicit_source_clock_and_nonperiodic_geometry(self):
        for run, positions in zip(self.runs, ([2.5, 9.8], [3.5, 4.5])):
            run.update(trajectory=run["ligand"]+".dcd", periodic=False, start=1,
                       source_frame_offset=12, source_frame_stride=3, time_step_ns=.5,
                       time_offset_ns=1.25)
            self.trajectory(run, positions)
        self.compare()
        values = self.rows("distances.csv")
        self.assertEqual([int(r["frame"]) for r in values], [15,15])
        self.assertEqual([float(r["ns"]) for r in values], [1.75,1.75])
        np.testing.assert_allclose([float(r["distance"]) for r in values], [9.3,4], atol=1e-5)

    def test_mismapped_residue_rolls_back(self):
        self.trajectory(self.runs[0], [9.8, 2.5])
        self.trajectory(self.runs[1], [3.5, 4.5])
        other = self.root / "mismapped.pdb"
        other.write_text(self.pdb.read_text().replace("TYR", "ASP"))
        self.runs[1]["topology"] = other.name
        with self.assertRaisesRegex(ValueError, "inconsistent residue"):
            self.compare()
        self.assertFalse(self.out.exists())

    def test_triclinic_image_against_explicit_neighbor_cells(self):
        dims = checked_box([12., 13., 11., 75., 85., 65.])
        basis = triclinic_vectors(dims, dtype=np.float64)
        vector = np.array([.78,.65,.47]) @ basis
        images = vector - np.array(list(product(range(-2,3),repeat=3))) @ basis
        expected = images[np.linalg.norm(images,axis=1).argmin()]
        np.testing.assert_allclose(minimum_image(vector, dims), expected, atol=2e-6)
        with self.assertRaisesRegex(ValueError,"missing unit cell"):
            checked_box(None)


if __name__ == "__main__":
    unittest.main()
