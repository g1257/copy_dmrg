#!/usr/bin/env python3
"""Estimate the KronLogger counter at the center of the final finite loop.

The default assumes one logger construction per growth or sweep step. --run
instead executes DMRG in a private temporary directory and reads its counter;
this can take as long as the calculation itself. Neither mode creates dumps.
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


def finite_loop_rows(text):
    uncommented = re.sub(r'"(?:\\.|[^"\\])*"|#[^\n]*',
                         lambda m: '' if m.group().startswith('#') else m.group(), text)
    matches = list(re.finditer(r'\bFiniteLoops\s*=\s*(.*?);', uncommented, re.DOTALL))
    if len(matches) > 1:
        raise ValueError('multiple FiniteLoops assignments')
    if not matches:
        return []
    matrix = matches[0].group(1).strip()
    rows = re.findall(r'\[([^\[\]]*)\]', matrix)
    remainder = re.sub(r'\[([^\[\]]*)\]', '', matrix)
    if not rows or not re.fullmatch(r'[\s\[\],]*', remainder):
        raise ValueError('unsupported FiniteLoops format')
    fields = [row.split(',') for row in rows]
    if any(len(row) != 3 for row in fields):
        raise ValueError('unsupported FiniteLoops row')
    return fields


def validate_input(text, options):
    incompatible = {'matrixvectorstored', 'matrixvectoronthefly', 'mettstargeting',
                    'targetingancilla', 'targetinancilla', 'debugmatrix', 'exactdiag'}
    for option in options:
        if option.lower() in incompatible:
            raise ValueError(f'unsupported SolverOptions entry: {option}')

    # Remove comments, but keep quoted strings intact, including any '#' in them.
    uncommented = re.sub(r'"(?:\\.|[^"\\])*"|#[^\n]*',
                         lambda m: '' if m.group().startswith('#') else m.group(), text)
    if re.search(r'\bgs\s*=\s*"?\s*PureState\s*\[', uncommented, re.IGNORECASE):
        raise ValueError('PureState expressions are not supported')

    for fields in finite_loop_rows(text):
        flags = fields[2].strip().strip('"')
        for flag in flags.split(':'):
            flag = flag.strip()
            if flag.lower() == '@onlyfastwft' or (flag.isdecimal() and int(flag) & 2):
                raise ValueError('onlyfastwft is not supported in any finite loop')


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
    validate_input(text, [item.strip() for item in options.split(',')])
    if 'kroneckerdumper' not in tokens:
        options += ',kroneckerdumper'
    new_value = f'"{options}"' if quoted else options
    text = text[:match.start('value')] + new_value + text[match.end('value'):]
    text = replace_assignment(text, 'OutputFile', '"kron_counter_probe"', required=True)
    text = replace_assignment(text, 'KroneckerDumperBegin', '0')
    text = replace_assignment(text, 'KroneckerDumperEnd', '0')
    return text


def integer_input(text, name, default=None):
    matches = list(assignment_pattern(name).finditer(text))
    if len(matches) > 1:
        raise ValueError(f'multiple {name} assignments')
    if not matches:
        if default is None:
            raise ValueError(f'missing or unsupported {name} assignment')
        return default
    value = matches[0].group('value').strip()
    if not re.fullmatch(r'\d+', value):
        raise ValueError(f'unsupported {name} value: {value}')
    return int(value)


def estimate_counter(text):
    n = integer_input(text, 'TotalNumberOfSites')
    if n < 4 or n % 2:
        raise ValueError('static estimate requires an even lattice of at least four sites')
    if integer_input(text, 'SitesPerBlock', 1) != 1:
        raise ValueError('static estimate requires SitesPerBlock=1')
    options = assignment_pattern('SolverOptions').search(text).group('value').strip(' "')
    if any(token.strip().lower() in {'geometryallinsystem', 'nofiniteloops'}
           for token in options.split(',')):
        raise ValueError('static estimate requires ordinary geometry and finite loops')
    rows = finite_loop_rows(text)
    if not rows:
        raise ValueError('no finite loops found')

    last_site = n // 2 - 1
    lengths = []
    for index, row in enumerate(rows):
        value = row[0].strip().strip('"')
        if value == '@auto':
            if index == 0:
                length = (n - 2) // 2
            elif last_site in (0, n - 2):
                length = n - 2 if last_site == 0 else -(n - 2)
            else:
                raise ValueError('@auto requires the previous loop to reach a boundary')
        elif re.fullmatch(r'[+-]?\d+', value):
            length = int(value)
        else:
            raise ValueError(f'unsupported finite-loop length: {value}')
        if length == 0:
            raise ValueError('zero-length finite loops are not supported')
        lengths.append(length)
        last_site += length

    repeat = integer_input(text, 'RepeatFiniteLoopsTimes', 0)
    first = integer_input(text, 'RepeatFiniteLoopsFrom', 0)
    last = integer_input(text, 'RepeatFiniteLoopsTo', len(lengths) - 1)
    if first > last or last >= len(lengths):
        raise ValueError('invalid finite-loop repeat range')
    lengths += lengths[first:last + 1] * repeat

    growth_steps = n // 2 - 1
    position = growth_steps if lengths[0] > 0 else growth_steps - 1
    counter = growth_steps
    centers = []
    for index, length in enumerate(lengths):
        direction = 1 if length > 0 else -1
        if index and (lengths[index - 1] > 0) == (length > 0):
            position += direction
        for step in range(abs(length)):
            if not 0 <= position < n - 2:
                raise ValueError('finite-loop schedule goes outside the lattice')
            left_sites = position + (2 if direction > 0 else 1)
            if index == len(lengths) - 1 and left_sites == n // 2:
                centers.append(counter)
            counter += 1
            if step + 1 < abs(length):
                position += direction
    if len(centers) != 1:
        raise ValueError(f'expected one center step in final loop, found {len(centers)}')
    return centers[0]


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
    parser.add_argument('--run', action='store_true', help='run DMRG and observe the counter')
    parser.add_argument('--dmrg', type=Path,
                        default=Path(__file__).resolve().parents[1] / 'build/dmrg/dmrg',
                        help='DMRG executable (default: build/dmrg/dmrg)')
    args = parser.parse_args()
    try:
        source = args.input.read_text()
        input_text = prepare_input(source)
        if not args.run:
            print(estimate_counter(source))
            print('Estimate: assumes one logger per growth/sweep step and no extra constructions.',
                  file=sys.stderr)
            return 0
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
