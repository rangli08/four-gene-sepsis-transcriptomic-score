import tempfile
import unittest
from pathlib import Path

import run_pipeline


class RunPipelineTests(unittest.TestCase):
    def test_runtime_environment_uses_system_temporary_directory(self):
        build_environment = getattr(run_pipeline, "runtime_environment", lambda *args: {})
        environment = build_environment(Path("/input"), Path("/output"))
        temporary_root = Path(tempfile.gettempdir())
        self.assertEqual(environment.get("PYTHONPYCACHEPREFIX"), str(temporary_root / "rang_lab_pycache"))
        self.assertEqual(environment.get("MPLCONFIGDIR"), str(temporary_root / "rang_lab_mpl"))


if __name__ == "__main__":
    unittest.main()
