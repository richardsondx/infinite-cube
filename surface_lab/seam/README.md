![Seam](banner.svg)

# Seam

Switch one wall and test the change in covariance.

![Seam example](../gallery/seam.png)

## Run Seam

Open [the offline viewer](../index.html#seam) in a local checkout and select **Seam**. Run the following command from the repository root.

```sh
python3 -m surface_lab seam --mask 15 --beta 2
```

Use four bits to enable wall couplings. The end caps stay active. Mask 15 closes the cube. With any wall absent, exposed-edge integration separates the cap half traces. The CLI reports the SU(2) interval in units of 10⁻¹⁵. A separate binary model with fixed 3-to-1 odds on active faces uses Loop Echo to reveal the four wall signs in order. Changing the mask changes the law. Revealing signs conditions a fixed law.

[Surface Lab gallery](../README.md) · [Python implementation](__init__.py) · [Regression tests](../../test_surface_lab.py)

## Cite Seam

```bibtex
@misc{dackam2026seam,
  author = {Dackam, Richardson},
  title = {Seam · Infinite Cube},
  year = {2026},
  url = {https://github.com/richardsondx/infinite-cube/tree/main/surface_lab/seam}
}
```

Include the commit used. [Machine-readable citation](CITATION.cff)

## Author

**[Richardson Dackam](https://richackam.com)** · Independent researcher in Toronto, Canada

[GitHub](https://github.com/richardsondx) · [LinkedIn](https://www.linkedin.com/in/richardsondx) · [X](https://x.com/RichardsonDx)
