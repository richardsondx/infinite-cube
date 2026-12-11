# Forge probe on the probe 9 leaf: what Astra proved, what is missing

**Status:** new note, first written on branch `probe/forge-astra-wilson-response`,
renamed to this lowercase name to match the repo's file pattern, then merged to main.
The campaign count in the LEDGER is unchanged. No earlier note was edited.
**Verdict on the parent problem:** unchanged. Neither a proof nor a disproof
of the Yang-Mills mass gap, and no part of the Clay statement is closed.

## Scope of this probe

One leaf only, taken from the LEDGER resume line for probe 9: certify the
filtered mixed-source residual and the sign at one threshold on the same
tuned Wilson family, or certify a failure of that transfer.

Method: Heureka's Forge the Missing Instrument (the merged candidate in
richardsondx/heureka, `tools/forge-the-missing-instrument/`), run with
GPT-6.3 Astra through OpenRouter as the proposer, the repo's exact controls
as one referee, and the Forge referee script as the closure gate. Handover
separation kept: proposer, referee, and this note's judgment are separate
steps, and the proposer graded nothing.

## Missing input found before the run: STATE.md

The task instructions for this run named a `STATE.md` and its cited notes
as the starting record. No `STATE.md` exists in this repository at remote
HEAD `52f58ed`, at the older local clone `5e50d81`, or in the Heureka repo.
What would recover it: the owner supplying the file, or a pointer to the
repository and path where it lives. This probe did not substitute a
different experiment for it. The active probe was identified instead from
merged notes only: the LEDGER in this folder ("Resume at probe 9"), the
tuned-source admission section 9 of this folder's README, and the Forge
Wilson replay record. If a STATE.md later names a different active probe,
this note's leaf choice should be re-checked against it.

## What the proposer established

Astra's full replies are kept with the run record (see replay below).
The load-bearing parts, restated:

1. The instrument can decide this leaf. The sign-transfer inequality in
   section 9 is exact, with no Gaussian step. With
   `D_xy = C^xy(s) - C^xy(s+h)` and `B_xy = C^xy(s+h) - C^xy(s+2h)`,
   the filtered residual is `E = D_uu + D_vv - 2 D_uv`, and
   `S(u) >= B_vv - q D_vv - rho (2 sqrt(D_vv E) + E)`, `rho = max(q, 1-q)`.
   The mixed term `D_uv` is indispensable: the two source norms measured
   separately do not determine the residual.
2. The missing theorem is now stated with quantifiers as estimate (W):
   for the specified tuned family at fixed physical box R, there exist
   `delta > 0` and `j0` so that for all `j >= j0`,
   `B_vv,j - q D_vv,j >= rho (2 sqrt(D_vv,j E_j) + E_j) + delta D_vv,j`.
   If (W) holds, then `S_j(u_j) >= delta D_vv,j > 0`, so the matched
   source has spectral weight at least `delta D_vv,j / (1-q)` in
   `(0, Gamma)` at every fine enough grid. That implication is proved.
3. Earliest failing step, in order:
   - First, the packet. The selected degree-four scalar formula, its
     matching coefficients, its tuning prescription, and its physical-time
     placement appear nowhere in this repository. The only record is the
     LEDGER resume line itself. Without them the mixed pairing
     `C^uv` cannot even be written down for the actual construction, and
     the bare-source substitution is already known to be invalid (the
     central-link flip distinguishes the bare source from the registered
     one).
   - Second, conditional on the packet: the proof needs a signed lower
     bound on `D_uv`, namely
     `D_uv >= (D_uu + (1 - eps^2) D_vv) / 2`.
     Positivity and Cauchy-Schwarz give only an upper bound on `|D_uv|`.
     Equal filtered norms would still not give it. The two filtered
     source vectors must be quantitatively aligned in the physical
     Wilson Hilbert space, and no scoped result in this repo gives that
     alignment on the tuned trajectory, nor the tuned proxy margin.
4. What this does not do, per open item:
   - Item 1 (finer grids, same box): this is the item the leaf belongs
     to. (W) is not established, so item 1 stays open.
   - Item 2 (bigger boxes): nothing here controls how the constants in
     (W) depend on box size. Open.
   - Item 3 (continuum construction, each required group): no theory is
     constructed and no axiom is checked. Open.
   - Item 4 (disproof): no admissible sequence violating (W) is
     exhibited. That Cauchy-Schwarz cannot supply the lower bound is
     not evidence the bound is false. Even a violation of (W) would
     kill this one estimate, not the gap. Open.

## Referee results

- `python3 research/released-wilson-cubes/check.py` exits 0.
- `python3 research/wilson-seam-returns/return_control.py` exits 0.
- `python3 infinite_cube.py periodic-wrap examples/periodic-wrap-inconclusive.json`
  runs and reports the example as inconclusive with no continuum verdict,
  as its note states.
- Forge referee on this cycle's record: `stop_prerequisite`,
  `goal_status: unresolved`. The gate refused closure because the
  deciding input is missing, which is the correct outcome for this run.

These controls grade the instruments. None of them is Wilson evidence
for or against (W).

## Replay instructions

Run from a machine with the two repositories and an OpenRouter account:

```sh
git clone git@github.com:richardsondx/infinite-cube.git
cd infinite-cube
git checkout main   # this note is merged on main
python3 research/released-wilson-cubes/check.py
python3 research/wilson-seam-returns/return_control.py
```

The Astra calls are recorded in the run folder outside this repo
(`infinite-cube-forge-astra-2026-12-11/` in the owner's workspace):
`context-summary.md` is the exact context given to the model,
`run_astra2.py` and `run_astra3.py` are the calls (model
`openai/gpt-6.3-astra`, reasoning high then medium, total cost $0.24),
`astra-out.txt` and `astra-out2.txt` are the full replies, and
`forge-record.jsonl` is the cycle record. Re-grade it with:

```sh
python3 /path/to/heureka/tools/forge-the-missing-instrument/scripts/referee.py \
  --finalization forge-record.jsonl
```

Expected last line: `stop_prerequisite`, `goal_status: unresolved`.

One replay warning: the stored OpenRouter key in the owner's connector is
a management key and cannot run inference (chat calls return 401
"User not found"). The run created a capped per-run inference key in the
same process and never stored it. A replay needs its own inference key.

## Next decision

One decision, for the owner:

Recover the degree-four scalar packet, or declare it lost and re-derive it.

- If it is recovered (from the chat or notes that ran probes 1 to 8, or
  from any file outside this repo), the next probe is fixed: write the
  packet into a new note in this folder, instantiate `C^uv(s)` and
  `C^uv(s+h)` on one member of the tuned family, and test the signed
  lower bound on `D_uv` in (W) at one threshold.
- If it is lost, the next probe is the re-derivation itself, as its own
  claimed task, and probe 9 stays blocked until it lands.
- What not to do next: more fixed-box Gaussian controls. The LEDGER
  already states they cannot supply the missing estimate, and this run
  confirms the missing piece is the packet plus a signed mixed-correlation
  estimate on the interacting tuned measure.
