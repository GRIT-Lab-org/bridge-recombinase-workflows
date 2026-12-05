import importlib.util
from pathlib import Path
import numpy as np

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "extract_pae.py"
spec = importlib.util.spec_from_file_location("extract_pae_public", SCRIPT)
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

def test_synthetic_token_layout():
    protein = "ACDEFGHIKLMNPQRSTVWY" * 11
    rna = "ACGU" * 26
    yaml = "sequence: " + protein + "\nsequence: " + rna + "\n" + "".join("id: %s\nsequence: ACGT\n" % c for c in "TUVW")
    layout, n = m.token_layout(yaml)
    assert len(layout) == 9
    assert layout[0] == ("A", "protein", 1, 220)
    assert layout[-1][-1] == n == 4 * 220 + 104 + 16

def test_matrix_loader(tmp_path):
    p = tmp_path / "pae.npz"
    np.savez(p, pae=np.array([[0., 2.], [6., 0.]]))
    a = m.load_matrix(p)
    assert (a[0,1] + a[1,0])/2 == 4.0
