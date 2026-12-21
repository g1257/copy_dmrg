#!/usr/bin/env python3
"""Focused tests for kron_counter.py; run with python3 -m unittest discover -s scripts/tests."""
import importlib.util
from pathlib import Path
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / "kron_counter.py"


def load_script():
    spec = importlib.util.spec_from_file_location("kron_counter", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class KronCounterTest(unittest.TestCase):
    def test_last_loop_and_center(self):
        script = load_script()
        log = """Finite loop number 0 with l=3. 2 more loops to go.
finite: left-block basis=10, right-block basis=10 sites=4+4
KronLogger: Hello from ctor, counter_=3
Finite loop number 1 with l=-6. 1 more loops to go.
finite: left-block basis=10, right-block basis=10 sites=5+3
KronLogger: Hello from ctor, counter_=7
finite: left-block basis=10, right-block basis=10 sites=4+4
KronLogger: Hello from ctor, counter_=8
finite: left-block basis=10, right-block basis=10 sites=3+5
KronLogger: Hello from ctor, counter_=9
"""
        self.assertEqual(script.find_counter(log), 8)

    def test_missing_or_ambiguous_center_rejected(self):
        script = load_script()
        for log in (
            "Finite loop number 1. 1 more loops to go.\nfinite: sites=5+3\nKronLogger: Hello from ctor, counter_=7\n",
            "Finite loop number 1. 1 more loops to go.\nfinite: sites=4+4\nKronLogger: Hello from ctor, counter_=7\nKronLogger: Hello from ctor, counter_=8\n",
            "Finite loop number 1. 2 more loops to go.\nfinite: sites=4+4\nKronLogger: Hello from ctor, counter_=7\n",
        ):
            with self.subTest(log=log), self.assertRaises(ValueError):
                script.find_counter(log)

    def test_rewrite_preserves_options_and_disables_dumps(self):
        script = load_script()
        source = '''##Ainur 1.0
SolverOptions="twositedmrg,KroneckerDumper";
OutputFile="data31";
integer KroneckerDumperBegin=7;
integer KroneckerDumperEnd=8;
'''
        result = script.prepare_input(source)
        self.assertIn('SolverOptions="twositedmrg,KroneckerDumper";', result)
        self.assertIn('integer KroneckerDumperBegin=0;', result)
        self.assertIn('integer KroneckerDumperEnd=0;', result)
        self.assertNotIn('OutputFile="data31"', result)

    def test_odd_center_is_not_silently_chosen(self):
        script = load_script()
        with self.assertRaisesRegex(ValueError, "odd"):
            script.find_counter("Finite loop number 0. 1 more loops to go.\nfinite: sites=4+3\nKronLogger: Hello from ctor, counter_=2\n")

    def test_restart_and_recovery_are_rejected(self):
        script = load_script()
        for option in ("restart", "recoveryEnableRead"):
            source = f'SolverOptions="twositedmrg,{option}";\nOutputFile="data";\n'
            with self.subTest(option=option), self.assertRaisesRegex(ValueError, "restart/recovery"):
                script.prepare_input(source)


if __name__ == "__main__":
    unittest.main()
