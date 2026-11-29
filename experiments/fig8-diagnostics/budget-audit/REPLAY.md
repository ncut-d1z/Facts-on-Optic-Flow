# Replay protocol: fig8-budget-audit-v1

This is a supplementary experiment diagnosing the Fig. 8 iteration budget. It does not replace the original paper-v1 run or any of its eight figures.

## Frozen experiment

- Original source revision: `0e99add3815f0d8f64e275db44451e9c614b3832`, recorded clean.
- Inputs: all 2,000 original Fig. 8 observation sets, 200 trials at each field-of-view diameter `[2,4,8,16,32,64,128,180,256,360]` degrees.
- The original geometry, noise realizations, point order, seeds, initialization, solver, and all tolerances remain unchanged.
- The maximum number of iterations is uniformly 200,000 instead of 2,000. Every case is restarted from the original default initialization, including cases that originally converged. There is no warm start.
- The driver links the existing frozen C++ solver and evaluator. It reads truth only after the solver returns, for evaluation. It does not implement a replacement solver or metric.
- `record_trace=false` retains the final iteration record, matching the original batch policy.
- Failures retain their actual solver status and candidate result. Metrics are evaluated by the original C++ evaluator and remain unavailable on solver failure.
- Original input and truth files are referenced relative to `results/paper-v1-final`; their hashes are preserved in `inputs.csv` and each run's `input_reference.json`. The files are already included in the original g8 raw-data archive and are not duplicated in this supplement.

`protocol.json` was written before starting the solves. It records the exact input-index hash, all relevant source-file hashes, static-library hashes, driver and runner hashes, original build environment, and protocol options. `COMPLETED.json` is written only after all 2,000 solves, original-input hash rechecks, and frozen-source checks finish.

## Commands

Build the original source and restore the original g8 archive so that the input files exist at `results/paper-v1-final/groups/g8/trials/s000/t000000/observations.csv` and the other paths named in `inputs.csv`. The original baseline `fig08/trials.csv`, `manifest.ini`, and `file_index.csv` are also needed. Exact floating-point reproducibility depends on the compiler, platform, and source; the original audit environment is recorded in `protocol.json`.

In the commands below, set three task-specific paths. `audit_dir` must be a fresh directory containing `budget_audit_driver.cpp` and `run_budget_audit.py`. The runner rejects an already-used output directory.

```bash
source_root=/absolute/path/to/Facts-on-Optic-Flow
audit_dir=/absolute/path/to/fresh-fig8-budget-audit-v1
eigen_include=/absolute/path/to/eigen3

g++ -O3 -std=c++17 \
  -I"$source_root/include" \
  -I"$source_root/build/generated" \
  -I"$eigen_include" \
  "$audit_dir/budget_audit_driver.cpp" \
  "$source_root/build/libfof_experiments.a" \
  "$source_root/build/libfof_core.a" \
  -o "$audit_dir/budget_audit_driver"

python3 -u "$audit_dir/run_budget_audit.py" \
  --repo-root "$source_root" \
  --output-dir "$audit_dir" \
  --jobs 3
```

The exact invocation used in this workspace was:

```bash
python3 -u /workspace/scratch/9893e69740fe/tmp/fig8-budget-audit-v1/run_budget_audit.py \
  --repo-root /workspace/scratch/9893e69740fe/Facts-on-Optic-Flow \
  --output-dir /workspace/scratch/9893e69740fe/tmp/fig8-budget-audit-v1 \
  --jobs 3
```

`commands.json` records the actual driver argv and return code for every trial. Driver return code 5 (`IterationLimit`) and 4 (other solver failures) are complete recorded outcomes, not missing runs. Return code 70 means the diagnostic wrapper itself failed; that aborts the audit before producing its completion marker.

## Files and statistical definitions

| File | Meaning |
|---|---|
| `inputs.csv` | The 2,000 fixed input identities and hashes, with baseline statuses |
| `summary.csv` | 2,000 paired baseline/extended rows, full metric values and statuses, actual iterations, final stopping quantities |
| `comparison.csv` | 20 aggregate rows: 10 fields of view × 2 iteration budgets |
| `runs/sNNN/tNNNNNN/` | Per-trial estimate, feature results, metrics, final trace, status, and original input references |
| `protocol.json` | Registered protocol and exact source/build/input provenance |
| `COMPLETED.json` | Completion counts and output hashes, created only after all runs and invariants pass |
| `commands.json` | Exact per-trial commands, return codes, and original early-termination consistency checks |
| `progress.jsonl` | Incremental paired results retained while the run executes |
| `budget_audit_driver.cpp` | Small entry point calling the original libraries |
| `run_budget_audit.py` | Python-standard-library experiment orchestration and aggregation |

Success counts use actual successful solver states. Correlation and scatter summaries include a case only when its solver succeeds **and** that metric has status `Valid`. `n_excluded` is `200 - n_valid` and therefore includes both solver failures and invalid metrics among successful solves. Means are arithmetic means; medians and all quantiles use linear interpolation at index `(n-1)*p` after sorting. Iteration quantiles include **all 200 attempts**, including failures that reached the cap. No missing or failed metric is replaced by zero, and no individual feature is discarded to make a ratio defined.

All 1,040 original successes and the original non-iteration-limit failures must terminate identically under the higher cap. The runner verifies that their `estimate.csv`, `features.csv`, `iterations.csv`, and `metrics.csv` remain byte-identical. Only status metadata recording the requested cap necessarily differs.
