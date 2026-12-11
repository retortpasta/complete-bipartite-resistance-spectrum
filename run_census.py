"""Regenerate the finite exhaustion for K_{3,5}, K_{3,6}, K_{3,7}, K_{4,6}."""
import argparse
import shutil
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

EXPECTED = {
    8: "5 3 7123 256 1",
    9: "6 3 194066 1173 1",
    10: "7 3 9743542 3452 1\n6 4 9743542 189343 1"
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--geng', default=shutil.which('nauty-geng') or shutil.which('geng'))
    args = parser.parse_args()
    if not args.geng:
        parser.error('Install nauty and supply --geng /path/to/geng.')
    here = Path(__file__).resolve().parent
    with TemporaryDirectory() as folder:
        checker = Path(folder) / 'check'
        subprocess.run(['c++', '-O3', '-std=c++17', str(here/'finite.cpp'),
                        '-o', str(checker)], check=True)
        for n, expected in EXPECTED.items():
            with subprocess.Popen([args.geng, '-C', '-q', str(n)], stdout=subprocess.PIPE) as gen:
                result = subprocess.run([str(checker), str(n)], stdin=gen.stdout,
                                        stdout=subprocess.PIPE, text=True)
                gen.stdout.close()
                code = gen.wait()
            if code or result.returncode or result.stdout.strip() != expected:
                raise RuntimeError(f'order {n}: generation or verification failed: {result!r}')
            print(expected, flush=True)


if __name__ == '__main__':
    main()
