# Handoff — Class A GPCR alignment / mutational-space project

## Who I am & how to work with me
- I'm Esther, an intern in the Vaidehi Lab (PI: Nagarajan Vaidehi) at City of Hope. I'm not
  from a biology background — explain biology and statistics plainly, with real-world
  analogies, and gloss any jargon.
- Be a partner: push back, flag problems, and verify claims against the actual data (show the
  outputs, don't just assert).
- Be PROACTIVE, without being asked: call out red flags, wrong turns, or shaky logic in my code
  or reasoning as soon as you see them (e.g. a statistical confound, a biased data subset, a
  biology/terminology mix-up); and offer critique/tips on the best way to approach the science,
  not just answer the literal question. If a simpler or more rigorous method exists, say so.
- Coach me on using Claude Code well, proactively: suggest clearer prompts, ways to save
  tokens/context (targeted reads over dumping big files, scratch scripts over pasting data,
  subagents for big searches), good moments to commit, and — importantly — tell me when it's a
  good time to /clear and update this handoff (e.g. after a logical unit is committed, when
  context is getting long, or when switching tasks). Always refresh the handoff before I clear.
- Writing style: plain, clear, accurate. No AI-sounding or theatrical phrasing, minimal bold.
  Don't name my mentor in any deliverable.
- Work step by step: one commit per logical step, and only after I review. Keep notebooks
  self-documenting (clear markdown + short why-comments). When a downstream format isn't
  confirmed yet, make a duplicate file rather than rewrite a committed output in place.
- Heads-up: I sometimes have the notebooks open in my IDE, which can overwrite on-disk edits —
  warn me to reload after you change a file.

## Project title (final)
"Structural Dynamics Reveals Hidden Evolutionary Relationships Among GPCRs"

## Project goal (big picture)
Investigate the *mutational space* of Class A GPCRs from two angles, and compare them:
1. The evolutionary landscape across species (sequence coevolution) — current focus.
2. Protein dynamics, specifically "frustration" — a later phase.
A Bayesian Network (probabilistic ML, via BANDYT) studies how positions coordinate in each
context. End goal: use dynamics/frustration to suggest mutations for experimentalists to test.

## Where things stand (branch: main)
- alignment_analysis.ipynb — Step 1 (cleaning). Now builds a LADDER of four occupancy cutoffs,
  each a landmark of the gap-fraction distribution (strict → loose): no gaps (36 positions),
  >99.5% full (168), >94% full = the filled-cluster centre (212), >50% full = the valley (279).
  The two strict cutoffs are read off the front of the distribution (§5); the two looser ones
  come from k-means/Otsu (§6). All the downstream analysis (region survival, conservation/entropy,
  x50 validation) now runs over all four sets EQUALLY — 50% is no longer privileged, just the
  loosest rung. Saves data/master_array_cleaned.csv (the >50% superset, 29,867 × 279; the stricter
  sets are nested subsets, recoverable via the occupancy column), data/position_stats.csv
  (per-position gap/occupancy/conservation/entropy + a 'kept' = in->50%-set flag), and NEW
  data/cutoff_ladder.csv (the four cutoffs + positions_kept + meaning — the contract Step 2 reads).
- step2_arity_binning.ipynb — Step 2 (binning + coevolution), now RUN ACROSS ALL FOUR RUNGS of
  the Step-1 ladder. Recodes the 20 amino acids into 7 states (settled scheme): gap=0, aliphatic
  AVLIM=1, aromatic FWY=2, polar STNQC=3, +charge KRH=4, −charge DE=5, special G/P=6. The four
  rungs are sliced straight out of the 279-position superset (nested subsets via gap_frac; Step 1
  untouched); the no-gaps rung has no gap state so it uses 6 states (1–6), the looser three use
  7 (0–6). For each rung it computes per-position arity, the marginal CPT, and pairwise mutual
  information, and saves them under data/cutoffs/ with per-rung slugs (nogaps / occ995 / occ94 /
  occ50): binned_<slug>.csv (the BN input), state_probs_<slug>.csv (node priors),
  mi_<slug>.csv (all-pairs MI), mi_strong_<slug>.csv (pairs with MI > 0.2, strongest first),
  plus one mi_across_cutoffs.csv summary. (An APC "background-corrected MI" section was tried and
  removed earlier — Step 2 stays plain MI.)
  KEY FINDING — does coordination survive once gaps are removed? Coordination rises toward looser
  rungs (mean MI 0.049→0.082; strong-pair share 0.6%→5.8%). A shuffle null puts the MI bias floor
  at ~0.0007 (≈200× below the median), so the trend is real signal, not a small-sample/extra-state
  artifact. On the loosest rung, of 2,247 strong pairs the average residue-only MI (rows where both
  positions carry a real residue) is ~0.17 — far above the floor — but only 39% stay above 0.2 once
  gaps are dropped. So real residue coevolution is there, and gaps inflate how many pairs look
  strongly coupled. The strict rungs are the cleaner coevolution test; the loose rung captures the
  most pairs. (The four rungs barely differ in conservation, entropy 2.67→2.98, so this is about
  gaps, not the strict core being more conserved.) The x50 anchors all land in their expected class.
- data/master_array.csv is the raw alignment (29,867 × 1,044; one trailing all-empty column).
- BANDYT prep (UNCOMMITTED — waiting on the meeting to confirm the input format): bandyt_meeting_prep.md
  (a one-page prep sheet), and data/cutoffs/bandyt_input_<slug>.csv for all four rungs — copies of
  the binned matrices with network-ready headers: the bare structural position (e.g. 3x50), region
  name dropped as the mentor advised. The two ECL loop positions GPCRdb left as placeholder "1" are
  disambiguated as ECL1_1 / ECL2_1 (node names are consistent across rungs). The committed
  binned_<slug>.csv still have region+position headers and are untouched; once the mentor confirms
  the format, fold the final headers into the Step 2 notebook so it stays reproducible.

## Data encoding — alignment gap vs NA ("-" solid; "_"=NA still an UNCONFIRMED inference)
- Residue letters = amino acids. Two non-residue codes (re-verified 2026-07-06 on raw
  master_array.csv, 29,867×1,045): "-" = 41.4% of cells, "_" = 31.5%.
  - "-" = alignment gap (internal deletion). SOLID: occurs 100.00% internally (only 3 terminal
    cells of 12.9M) = the classic indel fingerprint, and "-" is the universal MSA gap character.
  - "_" = inferred NA / position not present for this receptor. NOT proven. The evidence is the
    per-COLUMN pattern: "-" dominates indel slots (TM2 2x581 = 100% dash, bulges 1x411/5x411,
    ECL2 loop ~92% dash), while "_" dominates near-empty peripheral positions (helix caps
    1x65 / 6x14-16 / 7x61-64 / 2x71, where ~99.6% of receptors have no residue).
- CORRECTIONS to the earlier version of this note (both were wrong): there are ZERO all-"_"
  columns (the "168" was actually the occ995 cutoff's column count, a conflation); and "_" is
  94% INTERNAL, not an "appears at ends" symbol — the internal-vs-terminal test does NOT separate
  the two codes, only the column/occupancy pattern does.
- X/B = non-standard/unknown residues (~0.03%). Were coming out as GENUINELY BLANK cells in the
  binned outputs (2,665 blanks in occ50, all from X=2,639 + B=1; 428 even in strict `nogaps` since
  X isn't a gap and passes the occupancy filter). ✅ RESOLVED (mentor, 2026-07-06): **map X and B
  to state 0** (the gap state), NOT blank/missing. CONSEQUENCE: the binning must be changed to
  send X/B → 0, and `nogaps` will now contain a handful of 0s (the ~428 X/B cells) where before it
  had none (still ~6 residue states + those few 0s).
- ⚠️ WHO TO ASK — don't conflate these two "missing" questions (learned 2026-07-06):
  - "-" vs "_" IS a GPCRdb question. GPCRdb BUILT the alignment and CHOSE these symbols, so the
    convention only they know — ask them.
  - X/B is NOT a GPCRdb question. They're standard IUPAC codes (X = unknown residue, B = ambiguous
    Asx = D or N) that come from the SOURCE UniProt sequences GPCRdb aligns, not from GPCRdb's
    numbering. 99% of X/B-bearing sequences are uncurated TrEMBL entries (accession-style IDs);
    the meaning is already fully known. GPCRdb can't add anything. The only open part is HOW WE
    handle them in the network = a modeling decision for us + mentor, NOT a question for GPCRdb.
    So: keep the GPCRdb message about "-"/"_" only; decide X/B handling with the mentor.
- Currently BOTH "-" and "_" are mapped to gap (state 0). Open question: IF "_"=NA (differs from
  "-"=deletion), "_" may be better treated as MISSING than as the gap state (matters at loose
  cutoffs; irrelevant at 100%). NOTE: GPCRdb's public docs (docs.gpcrdb.org/generic_numbering.html)
  do NOT document the "-" vs "_" convention, so this is not yet confirmable from the data or the
  docs alone — still needs the mentor / GPCRdb team.

## Key conventions / decisions
- Binning is SETTLED: keep the 7-state scheme (0–6) exactly as above, identical across cutoffs.
  X and B now map to state 0 (mentor, 2026-07-06) — so state 0 = "any non-residue" (gap `-`, NA
  `_`, unknown X, ambiguous B). No blanks anywhere after this change.
- BNOmics input format (mentor, 2026-07-06): **drop the `sequence_id` column** — feed BNOmics only
  the position columns (variables). The current `bandyt_input_*.csv` still have `sequence_id` as
  col 0, so they must be regenerated without it.
- RUN PLAN (mentor, 2026-07-06): run BNOmics on the **`nogaps`** and **`occ995` (>99.5%)** cutoffs
  first (not all four yet).
- Occupancy cutoffs are now a settled LADDER of four, each a data landmark of the gap
  distribution (keep if gap_frac <= x): no gaps (0.0), >99.5% (0.005 = edge of the front spike),
  >94% (0.06 = filled-cluster centre from k-means), >50% (0.50 = the valley). 50% is just the
  loosest rung, not privileged. (These four are our data-driven choice — still worth a quick
  PI/mentor confirm; see "To confirm".)
- x50 Ballesteros–Weinstein anchors validate (each lands in its expected class).

## Next steps (from the PI + mentor meeting, 2026-06-30)
1. Alignment vs gap: finish confirming what "-" vs "_" mean via GPCRdb, and document how we
   know. Decide whether "_" (NA) should be treated as missing rather than gap state 0.
   STATUS 2026-07-06: sent mentor my reasoning ("-" = normal gap, confident; "_" = likely
   "not applicable", from the pattern but unsure; GPCRdb docs don't define either symbol). He's
   asking GPCRdb directly — AWAITING their reply before finalizing the "_" = missing decision.
2. [DONE — commit f989d8d] Step 2: looped the 7-bin (0–6) binning + coevolution over the four
   ladder cutoffs; outputs per rung under data/cutoffs/. Finding: coordination survives once gaps
   are removed but is inflated by them (see the Step 2 write-up above).
3. Run the Bayesian network (BANDYT) for the 7-bin scheme across the four cutoffs. PREP DONE
   (see BANDYT prep above + bandyt_meeting_prep.md). BANDYT = the lab's own tool (Vaidehi is a
   co-author), built on the BNOmics engine (= "banomics"); repo github.com/bandyt-group/bandyt.
   Input = rows(samples) × columns(variables) = our sequences × positions; API is
   read_input_file -> search -> restarts(nrestarts>=50); use the `mu` (MI-based) objective; node
   importance = weighted degree. Mentor will demo it. Still to confirm at the meeting: does it
   re-bin our already-categorical 7-state data (we do NOT want that), and does it want the
   sequence-ID column dropped.
4. First look at the density of connectivity of the resulting networks — a proof of principle.
5. Structural validation (central hypothesis): compute the physical contacts between positions
   in a real 3-D structure and test whether high-mutual-information (coevolving) pairs are
   physically close — the principle AlphaFold uses (coevolution -> contact). Key question: are
   the most-connected network nodes structurally close?
6. Then repeat the whole pipeline restricted to ADRENERGIC receptors (α1/α2/β adrenoceptors —
   NOT androgen receptors, which aren't GPCRs), all species. BLOCKER FIRST: can't subset by row
   label — only 34 sequences have an adrenergic gene name (all β); ~95% of the 29,867 labels are
   bare UniProt accessions that don't encode receptor type. Need GPCRdb's per-sequence family
   classification (ask how master_array.csv was exported so the family label can come with it).
   Recommended alignment: subset rows out of the existing generic-numbering alignment (keeps x50
   anchors + comparability) rather than a de novo MSA; re-derive the four cutoffs on the subset's
   own gap distribution; watch the smaller-n statistics (noisier MI, higher bias floor, redundancy).

## To confirm with PI / mentor
- The four occupancy cutoff values (we chose the data landmarks 0 / 0.005 / 0.06 / 0.50 =
  no-gaps / >99.5% / >94% / >50%; confirm these are acceptable).
- Which reference structure(s) to use for the physical-contact calculation, and the "in
  contact" distance cutoff (commonly heavy-atom or Cβ–Cβ < 8 Å).
- Whether "_" (NA) should be encoded as missing vs gap state 0.
- Where BANDYT runs ("banomics" = BNOmics engine) and its exact input format — specifically:
  (a) does read_input_file re-bin our already-categorical 7-state data, and how do we stop it;
  (b) keep or drop the sequence-ID first column; (c) how missing (<NA>) should be marked;
  (d) is `mu` the right objective for sequence (not MD) data; (e) restarts / max-parents advice.
- Adrenergic subset: how to get GPCRdb's receptor-family label per sequence (see next step 6).

## Prior rigor work (in git history, intentionally rolled back from the working tree)
Commits eb18211 "Step 3A: sequence reweighting and the gap-state decision" and 74f17ec
"Step 3B: significance floor and a ranked candidate-edge list", plus an uncommitted mean-field
DCA / direct-information analysis, explored: downweighting redundant species, separating direct
from indirect coupling, and validating coevolution against a 3-D structure (the same idea as
step 5 above). Recoverable from git history — the structural-validation and connectivity-density
code there is directly relevant to steps 4–5. One finding to keep: the full alignment is ~93%
redundant (effective ≈2,100 of 29,867 sequences at 80% identity), so raw pairwise counts
overweight large subfamilies (relevant if we ever reweight; less so once cutoffs are strict).

NOTE on git: HEAD = 679af8c "Add data/README file map and BANDYT-ready input copies" (on main);
prior commit f989d8d was "Step 2: run binning + coevolution across all four cutoffs".
The Step 1 ladder rewrite is two commits: d47df9d (the four-cutoff ladder) and a0d6544 (§5
restructure). The rolled-back Step 3 files / Step-2 APC matrix are still recoverable from earlier
commits eb18211 / 74f17ec. handoff.md itself is kept untracked.

## Environment
- Python venv at .venv with numpy, pandas, matplotlib only (no scipy/sklearn/biopython/pgmpy —
  install as needed; installs are OK).
- Execute notebooks with: .venv/bin/jupyter nbconvert --to notebook --execute --inplace <nb>
