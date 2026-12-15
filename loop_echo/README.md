![Loop Echo](banner.svg)

# Loop Echo

See which observation moves covariance from the residual into the prediction, and which observation cancels it. Two independent fair signs have zero covariance. Reveal their sum and their conditional means have covariance +1/2. The average within-group covariance is −1/2. Reveal their difference too and both return to zero. Reverse the order and the intermediate signs reverse.

Open [the interactive example](demo.html) locally alongside the banner. It illustrates this fixed four-row calculation. For your own finite law, run the exact Python tool from the repository root.

```sh
python3 -m loop_echo loop_echo/demo.json
python3 -m unittest test_loop_echo
```

## Read a trace

Supply a JSON object with an ordered list of distinct observation names in `order` and a nonempty list of `rows`. Each row contains a positive weight, two real probes F and G and a dictionary of observation labels. Use integers or rational strings such as `"1/3"` for numbers, and strings or integers for discrete labels. Weights are normalized automatically. No third-party packages are needed.

For every prefix, group rows by the labels seen so far. The CLI emits exact rational strings. The first row of output uses no observations.

| Field | Interpretation |
|---|---|
| cells | Number of distinct observed groups |
| predicted | Covariance of the two group means, weighted by group mass |
| residual | Weighted mean of within-group population covariances |
| delta | Change in predicted covariance since the preceding reveal |
| total | Original population covariance, equal to predicted plus residual |

Expanding the product around the two conditional means gives the decomposition. As a separate check, the tests average half the product of the two probe differences over independent pairs drawn within the same group. That reproduces the residual on 100 seeded laws.

Increments depend on reveal order. They do not identify causal effects. Empirical frequencies describe the supplied sample. Continuous observations require a specified discretization. The tool supplies no sampling error bounds or continuum guarantees.

## Cite Loop Echo

```bibtex
@misc{dackam2026loopecho,
  author = {Dackam, Richardson},
  title = {Loop Echo: Signed Covariance Traces for Finite Observations},
  year = {2026},
  url = {https://github.com/richardsondx/infinite-cube/tree/main/loop_echo},
  note = {Infinite Cube software module}
}
```

Include the exact commit you ran. See [machine-readable citation](CITATION.cff).

## Author

**[Richardson Dackam](https://richackam.com)** · Independent researcher in Toronto, Canada

[GitHub](https://github.com/richardsondx) · [LinkedIn](https://www.linkedin.com/in/richardsondx) · [X](https://x.com/RichardsonDx)
