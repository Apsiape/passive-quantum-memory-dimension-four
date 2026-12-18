"""Reproduce the finite examples. Use Python 3.11 or newer, with assertions enabled."""
import argparse
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path


def agrees(actual, expected):
    if type(expected) is float:
        return type(actual) in (float, int) and math.isclose(
            actual, expected, rel_tol=2e-12, abs_tol=2e-12)
    if type(actual) is not type(expected):
        return False
    if type(expected) is dict:
        return actual.keys() == expected.keys() and all(
            agrees(actual[k], expected[k]) for k in expected)
    if type(expected) is list:
        return len(actual) == len(expected) and all(
            agrees(a, b) for a, b in zip(actual, expected))
    return actual == expected


def reproduce():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gauge", action="store_true", help="also run the NumPy gauge tests")
    args = parser.parse_args()
    base = Path(__file__).resolve().parent
    results = {}
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as folder:
        for output in sorted((base / 'expected').glob('*.json')):
            name = output.name.split('.')[0]
            if name == "check_gauge" and not args.gauge:
                continue
            job = subprocess.run(
                [sys.executable, '-I', '-B', str(base / (name + '.py'))],
                cwd=folder, check=True, stdout=subprocess.PIPE)
            data = ((Path(folder) / output.name).read_bytes()
                    if output.name.endswith('.run.json') else job.stdout)
            results[name] = json.loads(data)
            if not agrees(results[name], json.loads(output.read_bytes())):
                raise ValueError('Numerical mismatch in ' + name)
            print('PASS', name, flush=True)
    pairs = [('direct', 'dual'), ('physical', 'characters'),
             ('scales', 'series'), ('mixed', 'lifted')]
    if len(results) != 10 + int(args.gauge) or any(not agrees(results[a], results[b]) for a, b in pairs):
        raise ValueError('Missing result or disagreement between paired calculations')
    print(len(results), 'programs and 4 pairs agree')


if __name__ == '__main__':
    reproduce()
