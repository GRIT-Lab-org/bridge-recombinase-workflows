# Contributors: Zi Jia Goh and Siyou He
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import squareform

import workflow as w


def write_cif(path, scores):
    path.write_text("data_test\nloop_\n_atom_site.B_iso_or_equiv\n"
                    "_atom_site.pdbx_PDB_model_num\n" +
                    "".join(f"{score} 1\n" for score in scores))


def stub_tmalign(directory, fail=False):
    binary = directory / "TMalign"
    if fail:
        body = "import sys\nprint('bad structure', file=sys.stderr)\nsys.exit(2)\n"
    else:
        body = (
            "import sys\nfrom pathlib import Path\n"
            "scores={('a_model', 'b_model'):(.81234,.82345), "
            "('a_model', 'c_model'):(.23456,.24567), ('b_model', 'c_model'):(.45678,.46789)}\n"
            "a,b=[Path(x).stem for x in sys.argv[1:]]\n"
            "x,y=scores[(a,b)]\n"
            "with Path(__file__).with_suffix('.calls').open('a') as f: f.write(f'{a},{b}\\n')\n"
            "print(f'TM-score= {x} (chain 1)\\nTM-score= {y} (chain 2)')\n")
    binary.write_text(f"#!{sys.executable}\n" + body)
    binary.chmod(0o755)
    return binary


class FilterTests(unittest.TestCase):
    def test_atom_mean_inclusive_threshold_and_unchanged_cifs(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            inputs = root / "data"
            inputs.mkdir()
            write_cif(inputs / "equal_model.cif", [60, 80])
            write_cif(inputs / "below_model.cif", [69.9, 70])
            write_cif(inputs / "unequal_model.cif", [100, 50, 50, 50])
            self.assertEqual(w.mean_atom_plddt(inputs / "unequal_model.cif"), (62.5, 4))
            selected = w.filter_plddt(inputs, root / "filtered")
            self.assertEqual([p.name for p in selected.glob("*.cif")], ["equal_model.cif"])
            self.assertEqual(w.sha256(selected / "equal_model.cif"), w.sha256(inputs / "equal_model.cif"))
            report = pd.read_csv(root / "filtered/plddt_filter.tsv", sep="\t")
            self.assertEqual(len(report), 3)
            self.assertEqual(report["retained"].sum(), 1)

    def test_missing_invalid_or_multimodel_confidence_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "invalid.cif"
            for scores in (["?"], ["nan"], [101], [-1]):
                write_cif(path, scores)
                with self.assertRaises(ValueError):
                    w.mean_atom_plddt(path)
            path.write_text("data_missing\n_entry.id missing\n")
            with self.assertRaises(ValueError):
                w.mean_atom_plddt(path)
            path.write_text("data_test\nloop_\n_atom_site.B_iso_or_equiv\n_atom_site.pdbx_PDB_model_num\n80 1\n90 2\n")
            with self.assertRaises(ValueError):
                w.mean_atom_plddt(path)

    def test_duplicate_models_are_not_silently_selected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            write_cif(root / "fold_a_model_0.cif", [80])
            write_cif(root / "fold_a_model_1.cif", [90])
            with self.assertRaisesRegex(ValueError, "Duplicate"):
                w.discover(root)


class CalculationTests(unittest.TestCase):
    def test_parser_and_pair_enumeration(self):
        self.assertEqual(w.parse_scores("TM-score= .8 (chain1)\nTM-score= .6 (chain2)\n"), (.8, .6))
        for text in ("TM-score= .8\n", "TM-score= 1.2\nTM-score= .5\n"):
            with self.assertRaises(ValueError):
                w.parse_scores(text)
        self.assertEqual(sorted(w.bounded_results(lambda x: x*x, iter(range(20)), 2)),
                         [x*x for x in range(20)])

    def test_known_normalization_upgma_and_newick(self):
        matrix = np.array([[1, .8, .2], [.8, 1, .4], [.2, .4, 1]])
        normalized, minimum, maximum = w.normalize(matrix)
        self.assertEqual((minimum, maximum), (.2, .8))
        self.assertAlmostEqual(normalized[0, 0], 4/3)
        distances = 1 - normalized
        np.fill_diagonal(distances, 0)
        hierarchy = linkage(squareform(distances), method="average")
        np.testing.assert_allclose(hierarchy, [[0, 1, 0, 2], [2, 3, 5/6, 3]], atol=1e-14)
        self.assertEqual(w.newick(hierarchy, ["a", "b", "c"]),
                         "('c':0.41667,('a':0.00000,'b':0.00000):0.41667):0.00000;\n")
        self.assertIn("'c':0.83333", w.newick(hierarchy, ["a", "b", "c"], 1))

    def test_bad_matrices_and_constant_scores_are_rejected(self):
        for matrix in (np.ones((3, 3)), np.array([[1, .2], [.3, 1]]),
                       np.array([[1, np.nan], [np.nan, 1]])):
            with self.assertRaises(ValueError):
                w.normalize(matrix)

    def test_numeric_and_na_labels_survive_all_saved_stages(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "raw.csv"
            source.write_text(",001,2,NA\n001,1,0.8,0.2\n2,0.8,1,0.4\nNA,0.2,0.4,1\n")
            normalized = w.normalize_tm(source, root / "03")
            self.assertEqual(normalized.name, "fulltm_norm.csv")
            hierarchy, labels = w.upgma(normalized, root / "04")
            tree = w.export_newick(hierarchy, labels, root / "05", legacy_lengths=True)
            self.assertIn("'001'", tree.read_text())
            self.assertIn("'NA'", tree.read_text())
            self.assertTrue((root / "05/tree_legacy_lengths.newick").exists())
            with self.assertRaises(ValueError):
                w.normalize_tm(source, root / "03")

    def test_failed_alignment_records_error_and_does_not_save_matrix(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            inputs = root / "input"
            inputs.mkdir()
            for name in ("a", "b"):
                write_cif(inputs / f"{name}_model.cif", [80])
            binary = stub_tmalign(root, fail=True)
            with self.assertRaisesRegex(RuntimeError, "bad structure"):
                w.pairwise_tmalign(inputs, root / "output", str(binary))
            metadata = json.loads((root / "output/run.json").read_text())
            self.assertEqual(metadata["status"], "failed")
            self.assertFalse((root / "output/tm_score_matrix.csv").exists())


class EndToEndTests(unittest.TestCase):
    def prepare_checkout(self, destination):
        destination.mkdir()
        for filename in ("pipeline.py", "workflow.py"):
            shutil.copyfile(w.ROOT / filename, destination / filename)
        shutil.copytree(w.ROOT / "scripts", destination / "scripts")
        inputs = destination / "data"
        inputs.mkdir()
        for name, values in {"a": [90, 90], "b": [60, 80], "c": [99, 89], "d": [69, 69]}.items():
            write_cif(inputs / f"{name}_model.cif", values)

    def test_full_pipeline_equals_numbered_stages_with_default_paths(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            full, staged = root / "full", root / "staged"
            self.prepare_checkout(full)
            self.prepare_checkout(staged)
            binary = stub_tmalign(root)
            subprocess.run([sys.executable, str(full / "pipeline.py"), "--tmalign", str(binary),
                            "--jobs", "2", "--save-alignments", "--legacy-lengths"],
                           cwd=root, check=True, capture_output=True, text=True)
            scripts = sorted((staged / "scripts").glob("*.py"))
            self.assertEqual(len(scripts), 5)
            for script in scripts:
                extra = ["--tmalign", str(binary), "--jobs", "1"] if script.name.startswith("02") else []
                subprocess.run([sys.executable, str(script), *extra], cwd=root,
                               check=True, capture_output=True, text=True)
            for name in ["02_pairwise/tm_score_matrix.csv", "03_normalized/fulltm_norm.csv",
                         "04_upgma/distance_matrix.csv", "04_upgma/upgma_linkage.csv",
                         "04_upgma/tree_labels.tsv", "05_tree/tree.newick"]:
                self.assertEqual((full / "results" / name).read_bytes(),
                                 (staged / "results" / name).read_bytes())
            matrix = pd.read_csv(full / "results/02_pairwise/tm_score_matrix.csv", index_col=0)
            expected = np.array([[1, .817895, .240115], [.817895, 1, .462335], [.240115, .462335, 1]])
            np.testing.assert_allclose(matrix, expected, atol=1e-15, rtol=0)
            self.assertEqual(len(pd.read_csv(full / "results/02_pairwise/pair_scores.tsv", sep="\t")), 3)
            self.assertEqual(len(list((full / "results/02_pairwise/alignments").glob("*.txt"))), 3)
            self.assertEqual(len(binary.with_suffix(".calls").read_text().splitlines()), 6)
            self.assertEqual(json.loads((full / "results/run.json").read_text())["status"], "complete")
            self.assertFalse((full / "results/01_filtered/cif/d_model.cif").exists())

    def test_raw_only_and_optional_historical_rounding(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            checkout = root / "checkout"
            self.prepare_checkout(checkout)
            binary = stub_tmalign(root)
            subprocess.run([sys.executable, str(checkout / "pipeline.py"), "--tmalign", str(binary),
                            "--raw-only", "--score-decimals", "3"],
                           cwd=root, check=True, capture_output=True, text=True)
            output = checkout / "results"
            self.assertFalse((output / "03_normalized").exists())
            matrix = pd.read_csv(output / "02_pairwise/tm_score_matrix.csv", index_col=0)
            self.assertEqual(matrix.loc["a", "b"], .818)
            self.assertEqual(len(list((output / "01_filtered/cif").glob("*.cif"))), 3)


if __name__ == "__main__":
    unittest.main()
