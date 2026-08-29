import gzip
import hashlib
import tempfile
import unittest
from pathlib import Path

from pipeline import io


class InputDownloadTests(unittest.TestCase):
    def test_materialize_input_copies_and_verifies_direct_source(self):
        payload = b"locked public matrix\n"
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "source.txt.gz"
            target = root / "raw" / "matrix.txt.gz"
            source.write_bytes(payload)
            materialize = getattr(io, "materialize_input", lambda *args, **kwargs: None)
            materialize(source.as_uri(), target, hashlib.sha256(payload).hexdigest(), decompress_gzip=False)
            self.assertTrue(target.exists())
            self.assertEqual(target.read_bytes(), payload)

    def test_materialize_input_decompresses_gzip_source(self):
        payload = b"decompressed public matrix\n"
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "source.txt.gz"
            target = root / "raw" / "matrix.txt"
            source.write_bytes(gzip.compress(payload, mtime=0))
            io.materialize_input(source.as_uri(), target, hashlib.sha256(payload).hexdigest(), decompress_gzip=True)
            self.assertEqual(target.read_bytes(), payload)

    def test_ensure_inputs_materializes_relative_targets(self):
        payload = b"repository input\n"
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "source.txt"
            source.write_bytes(payload)
            specs = [("01_raw_data/example/matrix.txt", source.as_uri(), hashlib.sha256(payload).hexdigest(), False)]
            ensure_inputs = getattr(io, "ensure_inputs", lambda *args, **kwargs: None)
            ensure_inputs(root, specs)
            self.assertEqual((root / specs[0][0]).read_bytes(), payload)


if __name__ == "__main__":
    unittest.main()
