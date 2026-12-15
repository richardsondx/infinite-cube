![Surface Lab](banner.svg)

# Surface Lab

Switch off a cube wall, inspect a character sum, or compare laws that agree on every partial view. Each panel answers a different question about what a finite measurement can establish.

## Preview gallery

| [Seam](seam/) | [Spectrum](spectrum/) | [Twins](twins/) |
|---|---|---|
| [![Seam](gallery/seam.png)](seam/) | [![Spectrum](gallery/spectrum.png)](spectrum/) | [![Twins](gallery/twins.png)](twins/) |
| Which interaction completes the surface? | Which representations contribute? | What do partial views miss? |

## Run locally

Open [index.html](index.html) from a local copy. The single file works offline. The Python commands use the standard library and [Loop Echo](../loop_echo/) from this checkout. Run from the repository root with Python 3.10 or newer.

```sh
python3 -m surface_lab seam --mask 15 --beta 2
python3 -m surface_lab spectrum --beta 2
python3 -m surface_lab twins
python3 -m unittest test_surface_lab
python3 -m surface_lab build
```

The last command regenerates the HTML from the template and finite examples. Use normal Python execution with assertions enabled. The models have distinct inputs. Finite covariances and representation labels do not determine a continuum spectrum.

## Cite Surface Lab

```bibtex
@misc{dackam2026surfacelab,
  author = {Dackam, Richardson},
  title = {Surface Lab · Infinite Cube},
  year = {2026},
  url = {https://github.com/richardsondx/infinite-cube/tree/main/surface_lab}
}
```

Include the commit used. [Machine-readable citation](CITATION.cff)

## Author

**[Richardson Dackam](https://richackam.com)** · Independent researcher in Toronto, Canada

[GitHub](https://github.com/richardsondx) · [LinkedIn](https://www.linkedin.com/in/richardsondx) · [X](https://x.com/RichardsonDx)
