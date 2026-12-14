from concurrent.futures import ProcessPoolExecutor
from subprocess import run, TimeoutExpired, DEVNULL
from itertools import product
from pathlib import Path
import sys, os

import numpy as np


CPU = 50
TIMEOUT = 15 #min


WORKDIR = Path(__file__).parent.parent
EXE = WORKDIR/"build/order_only/mc_lj2d"
OUTDIR = WORKDIR/"datas"

if sys.platform == "win32":
    EXE.with_suffix(".exe")


def main(x):
    N, rho, T = map(lambda u: round(u, 6), x)
    try:
        run([EXE, f"outdir={OUTDIR}", f"N={N},rho={rho},T={T}"],
            check=True, timeout=60*TIMEOUT, stdout=DEVNULL)
        print(f"[info] calc completed: N={N},T={T},rho={rho}", file=sys.stdout)
    except TimeoutExpired as e:
        print(f"[error] calc timeout {e.timeout:.1f}s: N={N},T={T},rho={rho}", file=sys.stderr)
        return x


if __name__ == "__main__":
    N = [128]
    rho = np.linspace(0.05, 0.65, 16)
    T = np.arange(0.42, 0.5, 0.01)

    tasks = product(N, rho, T)

    timeout_tasks = []
    with ProcessPoolExecutor(max_workers=min(CPU, os.cpu_count()-1)) as executor:
        for res in executor.map(main, tasks):
            if res is not None:
                timeout_tasks.append(res)
    print(f"[error] timeout tasks:\n{timeout_tasks}", file=sys.stderr)
