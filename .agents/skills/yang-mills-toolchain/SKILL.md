---
name: yang-mills-toolchain
description: Choose and run Infinite Cube tools for Wilson lattice simulations, finite certificates, spectral controls, and physical refinement. Use when deciding which Yang–Mills calculation to run or what its result can establish.
---

# Yang–Mills Toolchain

Start with the claim, its scope, and one outcome that would change the next decision. Choose the cheapest faithful control or calculation that could produce that outcome. Run from the Infinite Cube repository root.

| Question | Start here |
| --- | --- |
| Is this about the picture, translation, or a known spectrum? | Try `index.html`, `geometry`, `spectrum`, or `batch`; these are visualizations and controls. |
| Are joint interface fluctuations slow under block refresh? | Use [interface variance](../../../INTERFACE_VARIANCE.md) to search for a frozen mixture, audit its measured residual and compare nominal geometry. Only external rigorous inputs can certify a finite-span inequality. |
| Do we need a new finite Wilson measurement? | Use `wilson` for a single probe, `word-study` for mixtures, or `collective-study` when momentum or a collective direction matters. Use `plan` before spending on a sweep. |
| Are two refinements physically comparable? | Run `physical-loop-study --plan-only` first. Check physical lag, box, support, normalization, phase, and tuning. The tool does not establish nonperturbative matching or a continuum limit. |
| Do we have whole-cell correlation bounds or reflected scalar evaluations? | Use [Schwinger export](../../../EXPORT.md) to enclose moments. Verify selection and reconstruction separately. |
| Can an omitted block or a linear combination defeat the bound? | [Transfer Lens](../../../transfer_lens/README.md) checks exact forms, trace budgets and filtered moments. |
| Do we already have exact inputs for a bound? | Use `gram-audit` for a finite span, `paired-future` for a conditional variance reserve, `block-screen` for a separator, or `vacuum-audit` / `periodic-wrap` for time-boundary errors. |
| Can the data see a hidden soft mode or a spectral band? | Start with `spectral-ledger twins`. Then choose a [spectral or phase checker](references/instrument-index.md#standalone-research-replays) that accepts the evidence you already have. |
| Are we missing an estimator, a certified input, or a theorem? | Name the missing quantity and bound before building another tool. A checker with no rigorous inputs is not a proof; a faster simulation does not supply uniform state coverage. Use an exact control to try to break a proposed shortcut before spending on a bigger run. |

For **every public CLI command**, its input, output and a runnable starting point, see the [instrument index](references/instrument-index.md). It also maps standalone research replays to their prerequisites. Use `python infinite_cube.py <command> --help` as the source for flags on the current revision.

## Grade the result before recording it

- **Simulation:** record commit, group, action, geometry and boundary, couplings and spacings, actual physical lags, observable, seeds and diagnostics. Report sampling as sampling. Freeze data-selected directions before evaluating on independent chains. Monte Carlo sweeps are not Euclidean time.
- **Finite certificate:** name the exact or rigorously enclosed inputs and which physical state space the conclusion covers. A finite-span pass does not bound omitted directions. A failed sufficient test does not refute the mass gap.
- **Limit claim:** require a common bound at fixed physical time through tuned refinement and increasing volume, with matching to the same nontrivial continuum theory. A positive-energy witness must survive in the identified limit and exclude vacuum weight. Report missing inputs and inconclusive results without promoting them.

The older ZIP-based `proof-tools` bundle is **not** a public CLI command in this checkout. Its validators are not prerequisites for using this skill. Optional Handover or Heureka work may help choose a new experiment, but it cannot substitute for a missing estimate or theorem.

For publishing tools or routing decision-changing campaign evidence, follow the [contribution guide](../../../CONTRIBUTING.md). Do not put private runs in this public repo.
