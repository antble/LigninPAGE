# Reward tests of November 2026

Configs to rerun the tests on the Miscanthus agent. All are your `configs/biomass/RL config/RL_miscanthus_2stage.toml` (commit `8e864a9`) with the changes listed below and nothing else: batch 100, DAP with sigma 128 and rate 1e-4, seed 42, the same targets, weights and tolerances.

Run from a folder that holds `lignin_generator.model`:

    reinvent -l curve_s42.log <path>/configs/karl_tests/curve_s42.toml

`device` is `"cpu"` as in your file; we ran with `"cuda:0"`. Exact numbers will differ between machines.

## The configs

| File | Reward component | Stages and steps | Other changes |
|---|---|---|---|
| `sweep_molecule_s42.toml` | `LigninMoleculeTarget` (each molecule scored on its own) | stage 1: 2,679; stage 2 (bans): 166 | – |
| `sweep_mix025_s42.toml`, `sweep_mix050_s42.toml`, `sweep_mix075_s42.toml` | `LigninMixedTarget`, `population_fraction` 0.25, 0.5, 0.75 | as above | – |
| `curve_s42.toml` | `LigninCurveTarget` | stage 1 only: 2,679 | defaults of the component (below) |
| `curve_long_s42.toml` | `LigninCurveTarget` | stage 1 only: 2,000 | `target_mn = 2480`, `target_mw = 4620`, `target_beta_o_4_fraction = 0.80`, `target_beta_beta_fraction = 0.05`, `molecular_weight_tolerance = 400`, `integral_limit = 0.05`, `max_sequence_length = 2500` |

The population-only run is your file as it is.

- **Fixed stage lengths.** The step counts are those your config took with seed 42 (stage 1 met the tolerances at step 2,679, stage 2 at step 166). A stage of exactly N steps is written as `termination = "simple"`, `max_score = 0.0`, `min_steps = N - 2`, `max_steps = N + 100`.
- **Other seeds.** Change `seed` and the step counts to those of the population run of that seed. Ours: seed 43: 3,521 and 5,000 (stage 2 hit its limit); seed 44: 1,117 and 3,373.
- **`LigninCurveTarget` defaults:** `unit_mass = 196`, `size_bin_tolerance = 0.05`, `batch_memory = 10`, `integral_steps = 300`, `integral_limit = 0.15`, `count_credit = 1`. Its size target is a Schulz-Zimm distribution over whole units, solved to have the target Mn and Mw. See the docstring of `reinvent_plugins/components/comp_lignin_curve.py`.

## Evaluation

1. Sample each agent three times with `sample.toml` (1,000 molecules, 4,000 tokens, seeds 1, 2, 3).
2. Score each sample with your `compute_spider_metrics.py`.
3. Extra checks (peaks in the chain-length histogram, chemistry by chain length, hydroxyl content, monomer yield after cutting the alkyl-aryl ethers):

       python ensemble_checks.py --add "curve=samples_1.csv:SMILES"

## Code versions

- This branch, `karl/curve-reward`, holds all four reward components and the corrected branch-point count (`reinvent_ligningen/branching.py`).
- Our sweep runs were made on `karl/reward-mix` (commit `cd51a11`), before the branch-point correction. The correction on its own is the branch `karl/branching-fix` (one commit on top of `main`).
