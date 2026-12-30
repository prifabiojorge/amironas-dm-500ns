"""Small negative tests for the package trust boundaries."""
import tempfile
import unittest
from unittest.mock import patch
import common
from common import *
from validate import scan_bytes


class Boundaries(unittest.TestCase):
    def test_reject_private_information(self):
        with self.assertRaises(AssertionError):
            scan_bytes(b'/home/' + b'users/example/private/file')
        scan_bytes(b'archive/systems/example/reference.gro')

    def test_reject_modified_file(self):
        with tempfile.TemporaryDirectory(dir=BUILD) as folder:
            root = Path(folder)
            (root / 'data.csv').write_bytes(b'a,b\n1,2\n')
            (root / 'MANIFEST.json').write_text(json.dumps({'data.csv': {'sha256': '0'*64}}))
            with patch.object(common, 'ROOT', root), self.assertRaises(AssertionError):
                common.verify_manifest()

    def test_reject_parent_escape(self):
        with tempfile.TemporaryDirectory(dir=BUILD) as folder:
            root = Path(folder)
            (root / 'MANIFEST.json').write_text(json.dumps({'../outside.csv': {'sha256': '0'*64}}))
            with patch.object(common, 'ROOT', root), self.assertRaises(AssertionError):
                common.verify_manifest()


if __name__ == '__main__':
    unittest.main()
