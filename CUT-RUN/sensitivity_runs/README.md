# Sensitivity runs (December 2026)

One-setting reruns made to test whether either setting explains the lower DiffBind hit counts in the rerun. Neither is adopted in main: defaults stay `MAPQ=10` and `--slocal 2372`.

| Run | Script | Change from main |
|---|---|---|
| MAPQ 1, H3K9me3 (ME) only | `02_Cxt_Alignment/02.3.1_Filter_Bams_array.sh` | `MAPQ=10` -> `MAPQ=1` |
| `--slocal` 1000 | `03.1` MACS2 peak-calling script | `--slocal 2372` -> `--slocal 1000` |

Both runs also changed only output directories and absolute paths. The MAPQ 1 run set `MARKS <- c("ME")` in `05.0_DiffBind_Contrasts.R`. The contrast call is unchanged, so both runs use the same DiffBind call as main.

The origin of `--slocal 2372` is unknown (inherited from an earlier analysis).

## Results so far
- `--slocal 1000`: sites tested changed by -1 to -4%; hit counts were not recovered.
- MAPQ 1: sites tested changed by -5 to -14%; hit-count changes are confounded by the contrast call and are being re-tested.
