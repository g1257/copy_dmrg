#!/usr/bin/env python3
"""Find the KronLogger counter at the balanced cut in the final finite loop.

This runs DMRG in a private temporary directory; it can take as long as the
calculation itself. It does not generate KronLogger dumps. Restart/recovery
inputs are not supported because their external state cannot be safely staged.
"""

import argparse
import re
import subprocess
import sys
import tempfile
from pathlib import Path


def assignment_pattern(name):
    return re.compile(
        r'(?m)^(?P<prefix>[ \t]*(?:(?:integer|string)\s+)?'
        + re.escape(name)
        + r'\s*=\s*)(?P<value>"[^"\n]*"|[^;\n#]*)(?P<suffix>\s*;)'
    )


def replace_assignment(text, name, value, required=False):
    pattern = assignment_pattern(name)
    matches = list(pattern.finditer(text))
    if len(matches) > 1:
        raise ValueError(f"multiple {name} assignments")
    if not matches:
        if required:
            raise ValueError(f"missing or unsupported {name} assignment")
        return text + f"\ninteger {name}={value};\n"
    return pattern.sub(lambda m: m.group('prefix') + value + m.group('suffix'), text, count=1)


def prepare_input(text):
    pattern = assignment_pattern('SolverOptions')
    matches = list(pattern.finditer(text))
    if len(matches) != 1:
        raise ValueError('expected one simple SolverOptions assignment')
    match = matches[0]
    value = match.group('value').strip()
    quoted = value.startswith('"') and value.endswith('"')
    options = value[1:-1] if quoted else value
    tokens = [item.strip().lower() for item in options.split(',')]
    if any(token in {'restart', 'autorestart', 'recovery', 'recoveryenableread'}
           for token in tokens):
        raise ValueError('restart/recovery inputs are not supported in the isolated probe')
    if 'kroneckerdumper' not in tokens:
        options += ',kroneckerdumper'
    new_value = f'"{options}"' if quoted else options
    text = text[:match.start('value')] + new_value + text[match.end('value'):]
    text = replace_assignment(text, 'OutputFile', '"kron_counter_probe"', required=True)
    text = replace_assignment(text, 'KroneckerDumperBegin', '0')
    text = replace_assignment(text, 'KroneckerDumperEnd', '0')
    return text


def find_counter(log):
    loop_pattern = re.compile(r'Finite loop number\s+(\d+).*?\b(\d+) more loops to go')
    step_pattern = re.compile(r'\bfinite:.*?\bsites=(\d+)\+(\d+)')
    counter_pattern = re.compile(r'KronLogger: Hello from ctor, counter_=(\d+)')
    last_loop = None
    steps = []
    current = None
    for line in log.splitlines():
        loop = loop_pattern.search(line)
        if loop:
            last_loop = (int(loop.group(1)), int(loop.group(2)))
            steps = []
            current = None
            continue
        step = step_pattern.search(line)
        if step and last_loop is not None:
            current = (int(step.group(1)), int(step.group(2)), [])
            steps.append(current)
            continue
        counter = counter_pattern.search(line)
        if counter and current is not None:
            current[2].append(int(counter.group(1)))
    if last_loop is None:
        raise ValueError('no finite loop found in solver log')
    if last_loop[1] != 1:
        raise ValueError('the scheduled final finite loop was not reached')
    if not steps:
        raise ValueError('no finite steps found in the final loop')
    totals = {left + right for left, right, _ in steps}
    if len(totals) != 1:
        raise ValueError('inconsistent lattice sizes in the final loop')
    if next(iter(totals)) % 2:
        raise ValueError('odd lattice size: the center cut is ambiguous')
    centers = [step for step in steps if step[0] == step[1]]
    if len(centers) != 1:
        raise ValueError(f'expected one center step in final loop, found {len(centers)}')
    counters = centers[0][2]
    if len(counters) != 1:
        raise ValueError(f'expected one KronLogger counter at center, found {len(counters)}')
    return counters[0]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path, help='Ainur input file')
    parser.add_argument('--dmrg', type=Path,
                        default=Path(__file__).resolve().parents[1] / 'build/dmrg/dmrg',
                        help='DMRG executable (default: build/dmrg/dmrg)')
    args = parser.parse_args()
    try:
        input_text = prepare_input(args.input.read_text())
        executable = args.dmrg.resolve(strict=True)
        with tempfile.TemporaryDirectory(prefix='kron-counter-') as workdir:
            work = Path(workdir)
            (work / 'probe.ain').write_text(input_text)
            result = subprocess.run([str(executable), '-f', 'probe.ain'], cwd=work,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                    text=True, errors='replace')
            log_path = work / 'runForprobe.cout'
            log = log_path.read_text(errors='replace') if log_path.exists() else ''
            if result.returncode:
                raise ValueError(f'DMRG exited with status {result.returncode}:\n'
                                 + (result.stdout + '\n' + log)[-5000:])
            print(find_counter(log + '\n' + result.stdout))
    except (OSError, ValueError) as exc:
        print(f'kron_counter: {exc}', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
