from pathlib import Path
import json, re, sys

import numpy as np
import pandas as pd


WORKDIR = Path(__file__).parent.parent
DATADIR = WORKDIR/"datas"
PATTERN = r"^thermo-.*\.csv$"


def load_thermo(csv_f: Path) -> list[float]:
    with open(csv_f, "r") as fp:
        meta = json.loads(fp.readline().lstrip("#").strip())

    df_raw = pd.read_csv(csv_f, comment="#")
    N      = int(meta["nx"]) # N := nx == ny (总粒子数为 N^2)
    T      = float(meta["T"])
    rho    = float(meta["rho"])
    u      = float(df_raw["u"].mean())

    # ECMC 事件链压强方差远小于瞬时维里压强; interval == 0 时回退至 P_vir
    p_col  = "P_ecmc" if int(meta.get("interval", 1)) > 0 else "P_vir"
    P      = float(df_raw[p_col].mean())

    psi6   = float(df_raw["psi6_abs"].mean()) if "psi6_abs" in df_raw.columns else np.nan
    def_f  = float(df_raw["def_frac"].mean()) if "def_frac" in df_raw.columns else np.nan
    return [N, T, rho, P, u, psi6, def_f]


def default_out_name(df: pd.DataFrame) -> str:
    n_lo, n_hi = int(df["N"].min()), int(df["N"].max())
    t_lo, t_hi = df["T"].min(), df["T"].max()
    r_lo, r_hi = df["rho"].min(), df["rho"].max()
    n_s        = f"N{n_lo}" if n_lo == n_hi else f"N{n_lo}~{n_hi}"
    t_s        = f"T{t_lo:g}" if t_lo == t_hi else f"T{t_lo:g}~{t_hi:g}"
    r_s        = f"rho{r_lo:g}" if r_lo == r_hi else f"rho{r_lo:g}~{r_hi:g}"
    return f"thermo-{n_s},{t_s},{r_s}.parquet"


def main(pattern: str = PATTERN, out_name: str = "") -> pd.DataFrame:
    regex = re.compile(pattern)
    files = [
        p for p in sorted(DATADIR.glob("thermo-*.csv"))
        if regex.search(p.name)
    ]
    if not files:
        print(f"[error] no thermo csv matched pattern: {pattern}", file=sys.stderr)
        sys.exit(1)

    rows = [load_thermo(f) for f in files]
    cols = ["N", "T", "rho", "P", "u", "psi6_abs", "def_frac"]
    df   = pd.DataFrame(rows, columns=cols).sort_values(["N", "T", "rho"]).reset_index(drop=True)

    out  = DATADIR/(out_name if out_name else default_out_name(df))
    if out.exists():
        out.unlink()
    df.to_parquet(out, index=False)
    print(df.to_string(index=False))
    print(f"[info] matched {len(files)} files, saved to {out}", file=sys.stdout)
    return df


if __name__ == "__main__":
    pat = sys.argv[1] if len(sys.argv) >= 2 else PATTERN
    out = sys.argv[2] if len(sys.argv) >= 3 else ""
    main(pat, out)
