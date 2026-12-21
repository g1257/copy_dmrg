#!/usr/bin/env python3
"""Focused tests for kron_counter.py; run with python3 -m unittest discover -s scripts/tests."""
import importlib.util
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / "kron_counter.py"


def load_script():
    spec = importlib.util.spec_from_file_location("kron_counter", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class KronCounterTest(unittest.TestCase):
    def test_default_estimates_without_executing_dmrg(self):
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            marker = work / 'executed'
            executable = work / 'dmrg'
            executable.write_text(f'#!/bin/sh\ntouch "{marker}"\n')
            executable.chmod(0o755)
            for name in ('input31.ain', 'input342.ain'):
                fixture = SCRIPT.parents[1] / 'TestSuite' / 'inputs' / name
                result = subprocess.run([sys.executable, str(SCRIPT), str(fixture),
                                         '--dmrg', str(executable)], capture_output=True, text=True)
                with self.subTest(input=name):
                    self.assertEqual(result.returncode, 0, result.stderr)
                    self.assertEqual(result.stdout.strip(), '8')
                    self.assertIn('estimate', result.stderr.lower())
                    self.assertFalse(marker.exists())

    def test_run_option_executes_and_reads_counter(self):
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            executable = work / 'dmrg'
            executable.write_text('#!/bin/sh\nprintf "Finite loop number 0. 1 more loops to go.\\nfinite: sites=4+4\\nKronLogger: Hello from ctor, counter_=12\\n" > runForprobe.cout\n')
            executable.chmod(0o755)
            fixture = SCRIPT.parents[1] / 'TestSuite' / 'inputs' / 'input31.ain'
            result = subprocess.run([sys.executable, str(SCRIPT), str(fixture), '--run',
                                     '--dmrg', str(executable)], capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(result.stdout.strip(), '12')

    def test_static_schedule_directions_repeats_and_boundaries(self):
        script = load_script()
        base = 'TotalNumberOfSites=8;\nSolverOptions="twositedmrg";\n'
        cases = (
            ('FiniteLoops=[[-3,100,0],[6,100,0]];', 8),
            ('FiniteLoops=[[3,100,0],[-2,100,0],[-4,100,0]];', 8),
            ('FiniteLoops=[[3,100,0],[-6,100,0],[6,100,0]];\n'
             'RepeatFiniteLoopsTimes=1;\nRepeatFiniteLoopsFrom=1;\n'
             'RepeatFiniteLoopsTo=2;', 26),
        )
        for schedule, expected in cases:
            with self.subTest(schedule=schedule):
                self.assertEqual(script.estimate_counter(base + schedule), expected)

    def test_static_schedule_rejects_unsupported_and_unvisited_center(self):
        script = load_script()
        base = 'TotalNumberOfSites=8;\nSolverOptions="twositedmrg";\n'
        cases = ('FiniteLoops=[[3,100,0],[-1,100,0]];',
                 'FiniteLoops=[[3,100,0],[-8,100,0]];',
                 'FiniteLoops=[[3,100,0],[-L/2,100,0]];',
                 'SitesPerBlock=2;\nFiniteLoops=[[3,100,0],[-6,100,0]];')
        for schedule in cases:
            with self.subTest(schedule=schedule), self.assertRaises(ValueError):
                script.estimate_counter(base + schedule)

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

    def test_incompatible_solver_options_are_rejected(self):
        script = load_script()
        for option in ("MatrixVectorStored", "MatrixVectorOnTheFly", "MettsTargeting",
                       "TargetingAncilla", "TargetinAncilla", "debugmatrix", "exactdiag"):
            source = f'SolverOptions="twositedmrg,{option}";\nOutputFile="data";\nFiniteLoops=[[3,100,0]];\n'
            with self.subTest(option=option), self.assertRaisesRegex(ValueError, option):
                script.prepare_input(source)

    def test_fast_wft_in_any_loop_is_rejected_in_label_and_bitfield_form(self):
        script = load_script()
        for flag in ("@onlyfastwft", "@save:@onlyfastwft", "2", "3", "18"):
            for rows in (f'[3,100,{flag}],[-6,100,0]',
                         f'[3,100,0],[-6,100,{flag}]'):
                source = (f'SolverOptions="twositedmrg";\nOutputFile="data";\n'
                          f'FiniteLoops=[{rows}];\n')
                with self.subTest(flag=flag, rows=rows), self.assertRaisesRegex(ValueError, "onlyfastwft"):
                    script.prepare_input(source)

    def test_pure_state_expression_is_rejected(self):
        script = load_script()
        source = ('SolverOptions="twositedmrg";\nOutputFile="data";\n'
                  'FiniteLoops=[[3,100,0]];\ngs=PureState[0,0,1,1];\n')
        with self.assertRaisesRegex(ValueError, "PureState"):
            script.prepare_input(source)

    def test_comments_and_other_bitfields_do_not_trigger_rejection(self):
        script = load_script()
        source = ('SolverOptions="twositedmrg";\nOutputFile="data";\n'
                  '# gs=PureState[0,0]; @onlyfastwft\n'
                  'FiniteLoops=[[3,100,4],[-6,100,@save]];\n')
        self.assertIn('kroneckerdumper', script.prepare_input(source))

    def test_rejected_input_does_not_execute_dmrg(self):
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            source = work / 'input.ain'
            source.write_text('SolverOptions="MatrixVectorOnTheFly";\nOutputFile="data";\n')
            executable = work / 'dmrg'
            marker = work / 'executed'
            executable.write_text(f'#!/bin/sh\ntouch "{marker}"\n')
            executable.chmod(0o755)
            result = subprocess.run([sys.executable, str(SCRIPT), str(source), '--dmrg',
                                     str(executable)], capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('MatrixVectorOnTheFly', result.stderr)
            self.assertFalse(marker.exists())


if __name__ == "__main__":
    unittest.main()
