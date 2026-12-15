![Spectrum](banner.svg)

# Spectrum

See which representations carry the covariance.

![Spectrum example](../gallery/spectrum.png)

## Run Spectrum

Open [the offline viewer](../index.html#spectrum) in a local checkout and select **Spectrum**. Run the following command from the repository root.

```sh
python3 -m surface_lab spectrum --beta 2
```

For integer β from 1 through 6, the closed SU(2) cube has character weights proportional to d² a_d⁶ with a_d = 2 I_d(β)/β. The cap covariance is the variance of the log derivative of a_d. The program sums 18 dimensions with rational Bessel series bounds and a geometric bound for the rest. The interval endpoints are integer multiples of 10⁻¹⁵. Each displayed mode lists dimension, approximate probability, log derivative and contribution. The first nine bars are for inspection. Representation dimensions are not physical energies.

[Surface Lab gallery](../README.md) · [Python implementation](__init__.py) · [Regression tests](../../test_surface_lab.py)

## Cite Spectrum

```bibtex
@misc{dackam2026spectrum,
  author = {Dackam, Richardson},
  title = {Spectrum · Infinite Cube},
  year = {2026},
  url = {https://github.com/richardsondx/infinite-cube/tree/main/surface_lab/spectrum}
}
```

Include the commit used. [Machine-readable citation](CITATION.cff)

## Author

**[Richardson Dackam](https://richackam.com)** · Independent researcher in Toronto, Canada

[GitHub](https://github.com/richardsondx) · [LinkedIn](https://www.linkedin.com/in/richardsondx) · [X](https://x.com/RichardsonDx)
