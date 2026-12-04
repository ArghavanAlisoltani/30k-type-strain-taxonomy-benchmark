"""Test shell utilities, directional counts, and accession filtering."""
from __future__ import annotations

import importlib.util
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

def module(filename: str):
    spec = importlib.util.spec_from_file_location(filename.replace('.py', ''), ROOT / 'scripts/taxonomy/audit_dictionary.py')
    value = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(value)
    return value

di = module('audit_dictionary.py')


class ShellTests(unittest.TestCase):
    def test_shell_syntax(self):
        for script in ('scripts/fastani/fastani_run', 'scripts/mash/matrix2list.awk'):
            subprocess.run(['bash', '-n', str(ROOT / script)], check=True)

    def test_directional_counts_not_swapped(self):
        script = (ROOT / 'scripts/fastani/fastani_run').read_text()
        start = script.index("    awk -F'\\t' '") + len("    awk -F'\\t' '")
        end = script.index("\n    ' \"$raw_out\"", start)
        result = subprocess.run(['awk', '-F', '\t', script[start:end]],
                                input='B\tA\t90\t8\t12\nA\tB\t92\t7\t10\nA\tA\t100\t10\t10\n',
                                text=True, capture_output=True, check=True)
        self.assertEqual(result.stdout, 'B\tA\t90\t8\t12\n')

    def test_lower_triangle(self):
        with tempfile.TemporaryDirectory() as temp:
            src = Path(temp) / 'matrix input.txt'
            src.write_text('3\nA\nB 0.1\nC 0.2 0.3\n')
            subprocess.run(['bash', str(ROOT / 'scripts/mash/matrix2list.awk'), str(src)], check=True)
            self.assertEqual(Path(str(src) + '.pairs').read_text(), 'B\tA\t0.1\nC\tA\t0.2\nC\tB\t0.3\n')

class DictionaryTests(unittest.TestCase):
    def test_extra_accessions_not_silently_included(self):
        with tempfile.TemporaryDirectory() as temp:
            base=Path(temp); src=base/'dictionary.py'; man=base/'ids.txt'; exported=base/'result.tsv'
            id1='GCA_000000001.1'; id2='GCA_000000002.1'
            row=dict.fromkeys(di.RANKS,'X')
            src.write_text('GenID='+repr({id1:row,id2:row}))
            man.write_text(id1+'\n')
            result=di.audit(src, man, export=exported)
            self.assertEqual(result['extra_dictionary_accessions'],[id2])
            self.assertEqual(len(exported.read_text().splitlines()),2)
            self.assertNotIn(id2,exported.read_text())

    def test_reference_mismatch_reported(self):
        with tempfile.TemporaryDirectory() as temp:
            base=Path(temp); src=base/'dictionary.py'; man=base/'ids.txt'; ref=base/'reference.tsv'
            id1='GCA_000000001.1'
            row=dict.fromkeys(di.RANKS,'A')
            src.write_text('GenID='+repr({id1:row}))
            man.write_text(id1+'\n')
            ref.write_text('accession\tdomain\n'+id1+'\tB\n')
            result=di.audit(src,man,reference=ref)
            self.assertEqual(result['reference_field_mismatches'],1)

    def test_code_execution_rejected(self):
        with tempfile.TemporaryDirectory() as temp:
            base=Path(temp); src=base/'dictionary.py'
            src.write_text("GenID=__import__('os').system('exit 4')")
            with self.assertRaises(ValueError): di.load_dictionary(src)


if __name__ == '__main__':
    unittest.main()
