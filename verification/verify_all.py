"""Run the exact verifications using only the Python standard library."""
import subprocess
import sys
from pathlib import Path

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    for stem in ('check_interval','check_scope','trace_bound','small_primes','large_primes','lattice',
                 'path_residues','local_checks','cubic_graphs','check_residues','check_q9','check_rank_six',
                 'check_center','verify_two_counts','check_certificate'):
        print(stem,flush=True)
        subprocess.run([sys.executable,'-E',stem+'.py'],check=True,
                       cwd=Path(__file__).resolve().parent)
    print('All verification programs completed.')
