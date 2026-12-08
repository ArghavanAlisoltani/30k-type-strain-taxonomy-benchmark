"""Small TSV unit tests for eligibility logic; not scientific benchmark data."""
import importlib.util
import tempfile
import unittest
from pathlib import Path

path=Path(__file__).resolve().parents[2]/"01_selection"/"audit_inventory.py"
spec=importlib.util.spec_from_file_location("audit_inventory",path)
mod=importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

class TestInventory(unittest.TestCase):
    def test_exact_match_and_wrong_species(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)
            old=p/"old.tsv"; new=p/"new.tsv"; panel=p/"panel.tsv"
            old.write_text("species\tcount\nA\t5\nB\t4\n")
            new.write_text(old.read_text())
            panel.write_text("species\n"+"A\n"*5)
            _,ok=mod.audit(old,new,panel,"species","count","species",1,5)
            self.assertTrue(ok)
            panel.write_text("species\n"+"B\n"*5)
            _,ok=mod.audit(old,new,panel,"species","count","species",1,5)
            self.assertFalse(ok)
    def test_duplicate_species(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/"inventory.tsv"
            p.write_text("species\tcount\nA\t5\na\t6\n")
            with self.assertRaises(ValueError):
                mod.inventory(p,"species","count",5)

if __name__=="__main__":
    unittest.main()
