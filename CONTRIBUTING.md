# Contributing to Infinite Cube

Infinite Cube is the public toolkit. The private Yang–Mills campaign notebook is where agents accumulate evidence and decide what to investigate next. **Route by what you’re contributing, not by which repo happens to be open.**

| You have | Where it goes |
| --- | --- |
| A reusable simulator, CLI command, checker, visualization, or instrument fix | **Infinite Cube.** Include the implementation, how to run it, and tests with public or synthetic inputs. A prototype that is not ready to share stays private. |
| An unpublished result, exact certificate, route-retiring counterexample, or validated instrument that unlocks a specific campaign calculation | **Private `yang-mills-research`.** Submit under that repo’s evidence and independent-review process. Ordinary run logs, repeated controls, and speculation aren’t milestones. |
| A public tutorial, benchmark, or scoped research note | **Infinite Cube** when it helps readers use or verify its tools and all inputs are already public or explicitly cleared for release. State exactly what it proves or measures and what it doesn’t. A private campaign note is not cleared for release just because it was merged. |
| A reusable instrument **and** a new campaign result | **Split it.** Put the releasable tool and safe fixtures here. Put the unpublished result, raw outputs, and changed decision in the private notebook. The private note may pin the public commit. Don’t put private links or details in the public PR. |

## Submit a public change

1. Verify the destination, and read [AGENTS.md](AGENTS.md). Check related issues or open PRs so you don’t repeat work.
2. Use a branch or public fork. Keep a tool change with its usage example and a regression check. From the repository root, the README documents the test setup; run `python -m unittest discover -v` plus a relevant CLI smoke test or visual check, and say what you could not run.
3. Open a scoped PR to Infinite Cube. Explain the problem it solves, repeatable verification, and limits. Don’t publish private artifacts, embedded data, credentials, campaign notes, or links to restricted evidence. Don’t merge your own contribution unless the maintainer has explicitly assigned you that authority.

**Example:** A new bounded transfer-matrix checker with synthetic fixtures belongs here. Its first use on unpublished production runs belongs in the private notebook if it changes the campaign’s next decision. A standalone public note explaining the checker’s calibration can live beside it; it must not claim that a finite calibration settles the continuum mass gap.
