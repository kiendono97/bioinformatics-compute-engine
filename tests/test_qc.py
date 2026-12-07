import importlib.util
import tempfile
import unittest
from pathlib import Path
import numpy as np
import pandas as pd

spec = importlib.util.spec_from_file_location("qc", "scripts/qc.py")
qc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(qc)


class QCChecks(unittest.TestCase):
    def test_synthetic_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            matrix = "test-output/input/counts.tsv"
            report = qc.run_qc(matrix, tmp)
            lib = pd.read_csv(Path(tmp)/"library_qc.tsv", sep="\t")
            counts = qc.load_counts(matrix)
            np.testing.assert_allclose(lib.library_size, counts.sum(axis=0))
            cor = pd.read_csv(Path(tmp)/"correlation.tsv", sep="\t", index_col=0).to_numpy()
            np.testing.assert_allclose(cor, cor.T, atol=1e-12)
            np.testing.assert_allclose(np.diag(cor), 1)
            pc = pd.read_csv(Path(tmp)/"pca.tsv", sep="\t")
            self.assertEqual(pc.shape, (10, 3))
            self.assertGreater(abs(pc.PC1[:5].mean()-pc.PC1[5:].mean()), pc.PC1.std())
            self.assertGreater(report["explained_variance_ratio"][0], .1)
            self.assertEqual(len(report["input_sha256"]), 64)

    def test_reject_invalid_counts(self):
        base = pd.DataFrame(np.arange(40).reshape(10, 4)+1, index=[f"g{i}" for i in range(10)], columns=list("abcd"))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"bad.tsv"
            for val in [-1, .25, np.nan, np.inf]:
                d = base.astype(float).copy(); d.iloc[0, 0] = val
                d.to_csv(path, sep="\t")
                with self.assertRaises(ValueError):
                    qc.load_counts(path)
            d = base.copy(); d.iloc[:, 0] = 0; d.to_csv(path, sep="\t")
            with self.assertRaises(ValueError): qc.load_counts(path)
            path.write_text("gene\ta\ta\tc\td\ng1\t1\t2\t3\t4\n")
            with self.assertRaises(ValueError): qc.load_counts(path)


if __name__ == "__main__":
    unittest.main(verbosity=2)
