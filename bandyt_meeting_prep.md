# BaNDyT meeting — prep sheet

## Quick status to open with (say this, ~30 sec)
> "Quick status: Step 2 is done — I binned the alignment into the 7 states and ran mutual
> information across all four occupancy cutoffs. The main finding is that positions really do
> coordinate with each other, and it's real — the coordination survives even when I drop the gaps
> — but the gaps do inflate how strong it looks, so the strict cutoffs are the cleaner test and
> the loose one just catches more pairs. So the BaNDyT inputs are generated and ready: sequences ×
> positions, already
> discretized, one file per cutoff. I want to start today on the 36-position no-gaps set for a
> fast first run, then scale up to the looser ones. What I need from you is mainly getting BaNDyT
> actually running — setup, and whether `mu` is the right scoring — plus how it wants missing
> values marked. That last one ties to two open decisions: the `-` vs `_` gap meaning is really a
> GPCRdb question, but how we treat missing residues in the network I'd want your read on."

## What BaNDyT does, in plain terms
It takes a big table (rows = examples, columns = things you measured) and figures out **which
columns directly depend on which**, then draws that as a network of nodes and links. It was
built here for molecular-dynamics simulations, but the math works on any table like this.

## How this follows from what I already did
- In Step 2 I measured **mutual information** — for each *pair* of positions, do they change
  together? That's pairwise only.
- A Bayesian network goes further: it separates **direct** links from **indirect** ones. If
  position A drives B and B drives C, mutual information also lights up A–C even though nothing
  really connects them; the network keeps A–B–C and drops the fake A–C link.
- BaNDyT's recommended scoring option (`mu`) is **based on mutual information** — so the network
  is literally built on the quantity I already computed.

## The data I'm bringing (already prepared)
- Files: `data/cutoffs/bandyt_input_<rung>.csv` for the four cutoff rungs
  (`nogaps` 36, `occ995` 168, `occ94` 212, `occ50` 279 positions).
- Shape: **rows = sequences (~29,867), columns = positions** — this matches BaNDyT's
  "rows = examples, columns = variables" layout.
- Values: already **categorical, 7 states** (0 = gap/absent, 1–6 physicochemical classes).
  My data is *already discretized*, so BaNDyT should not re-bin it.
  - ⚠️ Open wrinkle: the `X`/`B` non-standard residues (~0.03% of cells) are currently written as
    **genuinely blank cells**, NOT state 0 — and they survive even into the strict `nogaps` set (X
    isn't a gap, so it passes the occupancy filter). Need to decide how to encode them (see Q1).
- Headers: the **bare structural position** (e.g. `3x50`), region name removed, as advised. Two
  loop positions GPCRdb labeled `1` are kept apart as `ECL1_1` / `ECL2_1`.

## How to actually start it — step by step
I do NOT paste BaNDyT's source code into my own file. BaNDyT is a *package I install once*, then
in my own notebook I just `import bandyt` and call its functions — the same way I `import pandas`.

1. **Get BaNDyT set up** (mentor will point to where it lives). Installing it = install the Python
   packages it needs, then compile its C++ core once: from inside the bandyt folder run
   `touch ofext.cpp` then `make`. If it's already on a lab machine, skip this.
2. **Open a new Jupyter notebook** (or copy the tutorial notebook) somewhere Python can see the
   `bandyt` package, and point it at one of my input CSVs. Note: the notebook's working folder may
   not be my project folder, so I may need to copy the CSV next to the notebook or use the full path.
3. **Run the network** (this is the whole core — four lines):
   ```python
   import bandyt
   dt   = bandyt.read_input_file('bandyt_input_nogaps.csv')  # start small: 36 positions
   srch = bandyt.search(dt)          # set up the network search
   srch.restarts(nrestarts=50)       # the search is random -> repeat >=50x, keep the best
   ```
4. **Save and view the result:**
   ```python
   srch.dot(path='adrenergic_nogaps')                                   # a .dot picture of the network
   bandyt.convert_bn_to_igraph(srch, fout='nogaps.pickle', format='pickle')
   bandyt.getGraphProp('nogaps.pickle', 'nogaps-properties')            # weighted-degree CSV + GraphML
   ```
   - The `.dot` file is the network picture (open with Graphviz, or import the GraphML into Cytoscape).
   - The properties file gives each position's **weighted degree** (how central it is) — exactly the
     "most-connected positions" measure I need for the next steps.

- **Scoring options:** `mdla` (AIC), `mdlb` (MDL/BIC), `mu` (mutual-information based). Plan to use
  `mu` — link strengths on a 0–1 scale, fewer false links. (Ask how to set it — see questions.)

## The exact files I'll point to
| File | What it is / why |
|---|---|
| `data/cutoffs/bandyt_input_nogaps.csv` | **Start here.** Smallest input (36 positions) → fastest first run. Rows = sequences, columns = positions, values = the 7 states. |
| `data/cutoffs/bandyt_input_occ995.csv`, `_occ94.csv`, `_occ50.csv` | The three looser cutoffs (168 / 212 / 279 positions). Run the same way once the small one works. |
| `data/cutoffs/mi_strong_occ50.csv` | My Step-2 strongly coordinated pairs (MI > 0.2). Sanity check: BaNDyT's strongest links should overlap these. |
| `data/cutoffs/mi_across_cutoffs.csv` | One-line-per-cutoff summary of the coevolution signal — handy if asked what the four cutoffs look like. |

## Questions to ask
1. My data is **already categorical (7 states)** — how do I stop `read_input_file` from
   re-binning it, and how should missing values be marked? Specifically: `X`/`B` unknown residues
   are currently **blank cells** (not state 0) — does BaNDyT want a blank, its own missing code, or
   should I fold them into a state? (Same "how to encode missing" question as `_` vs `-`.)
2. Do I keep the **sequence-ID first column**, or does BaNDyT expect only variable columns?
3. Is `mu` the right scoring choice here, since it was designed for dynamics data, not sequences?
4. How many **restarts** for a table this size, and how do I know it converged?
5. With ~279 columns, should I limit **parents per node** or block/force any links to keep it
   tractable? (This is why I binned down to 7 states.)
6. How do I **export the links** so I can later check them against a 3-D structure?
7. Where does BaNDyT **run** (the lab machine / "banomics" = BNOmics engine), and how do I get set up?

## Setup notes
- Needs its C++ core compiled once (`touch ofext.cpp` then `make`, run inside the bandyt folder),
  plus Python packages: numpy, pandas, seaborn, matplotlib, pydot, igraph, networkx (and graphviz
  for PDF pictures). My venv only has numpy/pandas/matplotlib — expect installs, or it may already
  be set up on a lab machine.
- Repo: github.com/bandyt-group/bandyt · tutorial: github.com/bandyt-group/bandyt-tutorial
  (the "single-residue-based approach" notebook is the closest to my setup).

## One line that shows I get the big picture
BaNDyT is really a **dynamics** tool (its normal input is simulation frames). I'm pointing it at
**evolutionary sequences** instead — same "rows × columns → dependency network" machinery. So
this run is also a warm-up for the later dynamics/frustration phase.
