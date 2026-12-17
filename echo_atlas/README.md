# Echo Atlas

**Infinite Cube · Spectral tools**

Can a signal persist after its location has been forgotten? With 64 freshly drawn labels, the default experiment retains 100% of its weight in the selected band when pooled and 1.56% when tagged. The remaining 98.44 percentage points come from pairs of different labels.

![Echo Atlas showing pooled and tagged correlations and the signed difference](preview.png)

## Try the experiment

Open EchoAtlas.html locally in a recent browser. No server, network or dependencies are required for the built-in experiment. Keep signal retention, lag and cutoff unchanged while switching Fresh locations to Fixed locations. The pooled time series stays identical. The address-sensitive reading changes from 1/K to one in the slow band when y=0 versus y=1 and 0<s≤x.

## Run a finite law

Python 3 and NumPy are required for the reader. Run these commands inside echo_atlas/.

    python3 atlas.py --example > chain.json
    python3 atlas.py chain.json > reading.json

Load reading.json in the page. Try the supplied 8-state sample. Labels are a partition of the states. The JSON input requires P (rows of transitions), pi (positive stationary distribution), labels (one string per state), signal (one real number per state). Use integers or exact rational strings. The reader checks row sums, detailed balance and positive semidefiniteness with rational arithmetic for 2 to 96 states. Its numerical spectral weights use NumPy eigendecomposition of the symmetric conjugate; eigenvalues closer than 1e-10 are grouped. Near-cut and very small weights require independent verification. The address guess is computed exactly by reversing the chain using detailed balance. Use trusted, reasonably sized input only.

## What is measured

For a centered unit signal g and its pieces g_i=1_{label=i}g the instrument computes the mass of g and the sum of masses of g_i in the closed transfer interval [s,1]. Correlations at lag n use the same measures weighted by x^n. The difference of the band weights is the sum of all off-diagonal projected inner products. These can have either sign. Tags can introduce stationary components. A tag does not change the chain. It changes which observable is tested. No actual continuum field, renormalization map or proof certificate is supplied by the simulator.

For optional UI tests install Playwright for Python with Chromium and run python3 ui_check.py, optionally passing a Chromium executable path.


Each row in `modes` contains the transfer eigenvalue, pooled weight and tagged weight. The matching `cross_by_mode` entry subtracts tagged from pooled. The browser exports their signed sum above the inclusive cutoff as `crossBand`. The guess is the best one-step label prediction probability given the next state. The browser checks the shape of imported readings. Regenerate them from trusted chain data to check the underlying law.

## Author and citation

Richardson Dackam · [Infinite Cube](../README.md)

Cite [the toolkit](../CITATION.cff) and record the Echo Atlas revision, chain input and cutoff so others can reproduce the reading.
