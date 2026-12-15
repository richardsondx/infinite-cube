![Twins](banner.svg)

# Twins

Find a disagreement hidden from every partial view.

![Twins example](../gallery/twins.png)

## Run Twins

Open [the offline viewer](../index.html#twins) in a local checkout and select **Twins**. Run the following command from the repository root.

```sh
python3 -m surface_lab twins
```

The inputs are two synthetic laws on eight signs with weights 2 ± FG, where F and G are products of four distinct signs each. The tool verifies all 1,024 seven-link marginal bins and the two covariances using Loop Echo. Summing out one sign erases the difference, so all smaller marginals agree too. This is a finite witness of incomplete information. It does not establish ambiguity under a specified physical action.

[Surface Lab gallery](../README.md) · [Python implementation](__init__.py) · [Regression tests](../../test_surface_lab.py)

## Cite Twins

```bibtex
@misc{dackam2026twins,
  author = {Dackam, Richardson},
  title = {Twins · Infinite Cube},
  year = {2026},
  url = {https://github.com/richardsondx/infinite-cube/tree/main/surface_lab/twins}
}
```

Include the commit used. [Machine-readable citation](CITATION.cff)

## Author

**[Richardson Dackam](https://richackam.com)** · Independent researcher in Toronto, Canada

[GitHub](https://github.com/richardsondx) · [LinkedIn](https://www.linkedin.com/in/richardsondx) · [X](https://x.com/RichardsonDx)
