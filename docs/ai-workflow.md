# Working with two AI models (Gemini + Claude) on materials modelling

A general workflow for computational materials work (crystal plasticity, continuum process models,
phase field, DFT/MD parameterisation, surrogates) where two assistants from different vendors share
the work. `multiform` is the worked example throughout, but nothing here depends on it.

The idea in one sentence: **each model does the job it is best at, each checks the other, the
repository is the only source of truth, and the simulation codes have the last word.**

## Ground rules

These hold in every step below.

1. **The repository is the record.** Specs, parameters, decisions and results live in version control.
   A chat transcript is not a record; anything worth keeping is copied into the repo with its source.
2. **No number without a source or a run.** A value an AI model states (an elastic constant, a CRSS, a
   hardening exponent, a convergence rate) is a lead, not data. It enters a parameter file only with a
   citation you have opened yourself (page, table or figure) or a run manifest that produced it.
3. **Criteria before results.** Pass/fail criteria are written before anyone, human or model, looks
   at the result. If a criterion changes afterwards, the V&V record says so and why.
4. **Log who produced what.** Every non-trivial contribution is attributed to Gemini, Claude or the
   human in the model log ([template](templates/model-log.md)), including which model reviewed it.
   This makes it possible to audit later which claims were checked independently.
5. **Independent review means a fresh context.** The reviewing model gets the artifact and the spec,
   not the author model's reasoning or chat history, so it cannot simply agree with an argument it
   was shown. Use [the review request template](templates/review-request.md).
6. **Disagreement is a signal, not a vote.** When the two models disagree, neither wins by default:
   the disagreement goes to a source, a hand calculation or a test case.
7. **Stay within both vendors' terms.** In particular, do not use either model's outputs to train or
   fine-tune a competing general-purpose language model. Training a physics surrogate (e.g. a neural
   network mapping strain path to stress) on *simulation* data is ordinary scientific work and is not
   that. Check the current terms yourself; they change:
   [Gemini API additional terms](https://ai.google.dev/gemini-api/terms),
   [Anthropic consumer terms](https://www.anthropic.com/legal/consumer-terms) and
   [Anthropic commercial terms](https://www.anthropic.com/legal/commercial-terms).
8. **Nothing confidential leaves without a decision.** Unpublished data, proprietary material cards or
   export-controlled alloy information go to a model only if you have decided its data handling is
   acceptable for that material.

## Who does what, by default

These are starting defaults based on where each tool tends to be strong. Swap roles whenever one does
a step better on your problem; what matters is that the author and the reviewer differ.

| Strength | Lean on |
| --- | --- |
| Sweeping many papers, very long documents, search-grounded lookups, Google ecosystem (Colab, Drive, GCP) | Gemini |
| Writing and refactoring code in the repo, input decks, tests, V&V cases, long agentic edits, technical writing | Claude |
| Critiquing a spec, a derivation, a diff or an analysis written by the other model | whichever one did *not* write it |

## The workflow

### 1. Frame the problem (both)

Write a short spec with [templates/problem-spec.md](templates/problem-spec.md): the physical question,
the length and time scales, the mechanisms in and out of scope, the codes and models chosen, the
quantities of interest and the acceptance criteria with numbers. One model drafts it with you; the
other critiques it for missing mechanisms, inconsistent scales and untestable criteria.

*Output:* a committed spec, plus the critique and how each point was resolved, in the model log.

*multiform example:* the architecture, roadmap and V&V plan (phases 0-5, test IDs CV-\*, SV-\*, VAL-\*)
is this spec at project scale; each `vv/phaseN/README.md` is the spec at phase scale.

### 2. Literature and data (mostly Gemini, checked by Claude)

Gemini sweeps the literature with search grounding and long context: candidate papers, reported
parameters (elastic constants, CRSS, hardening and rate-sensitivity laws, texture data), the conditions
they were measured or fitted under, and known disagreements between groups. For each candidate value,
record it in a provenance log ([templates/parameter-provenance.md](templates/parameter-provenance.md))
as *unverified*.

Then Claude (or you) checks each entry: open the source, confirm the value, units, temperature, strain
rate and fitting model, and check physical plausibility (Born stability for elastic constants,
CRSS and Taylor factor against the measured yield stress, sign and order of magnitude of hardening).
Only *verified* entries move into a material card, and the card cites the source the way a paper would.

Digitised data (values read off a figure) is labelled as digitised, with the figure number and the
method (by eye, or a digitiser tool with its calibration).

*Output:* provenance log, material card with citations, digitised reference data with provenance.

*multiform example:* [`materials/al_aa1200_liu2010.yaml`](../materials/al_aa1200_liu2010.yaml) separates
`from_text` (stated in the paper), `assumed` (read off a figure or not stated) and the elastic source.

### 3. Build the model and code (mostly Claude, reviewed by Gemini)

Claude writes the input decks, coupling code, analysis scripts and unit tests in the repo, on a branch,
following the repo's conventions (frames, Euler-angle convention, units). Each change lands as a pull
request. Gemini reviews the diff with a fresh context and the spec, looking for physics and numerics
problems: wrong frame or passive/active rotation, a sign convention, a missing objective stress rate,
a time step that violates a stability limit, a test that cannot fail.

*Output:* reviewed PRs with tests; review points and their resolution in the PR or the model log.

*multiform example:* orientation conventions are pinned by `tests/test_orientation.py`, so a convention
error caught in review becomes a test, not just a comment.

### 4. Verify first (the codes decide)

Before any comparison with experiments:

- **Code verification:** analytical solutions and manufactured solutions; each code's own regression
  suite on your machine.
- **Solution verification:** mesh (or RVE grid and grain count), time-step and tolerance convergence
  for every quantity of interest, with an estimated discretisation error.
- **Benchmarks:** reproduce a published case before trusting a new one.

Neither model's say-so counts here. A model can propose the convergence study and write the scripts;
the pass/fail comes from the runs and their manifests.

*multiform example:* [`vv/phase0/regression.md`](../vv/phase0/regression.md) and the plan's CV-\* and
SV-\* tests; every run goes through `scripts/run_damask.sh` so it has a `manifest.json`.

### 5. Run where it fits

| Work | Where |
| --- | --- |
| Development, unit tests, small RVEs and meshes | the dev machine (here: WSL2 laptop, see `env/INSTALL.md`) |
| Large CPU parameter sweeps and RVE batches | cloud CPU VMs (e.g. GCP spot VMs), with the same pinned environment |
| GPU work: surrogate training, ML potentials | a GPU notebook (Colab) or the local GPU, with Gemini in Colab for notebook help |

Wherever it runs, the job uses the locked environment, writes a manifest (inputs, outputs, code
versions, hashes, wall time) and copies results back to a known location outside the repo. Only the
small, curated evidence (tables, figures, digitised data) goes into `vv/`.

### 6. Analyse and validate (both, adversarially)

One model analyses the results (post-processing scripts, figures, a first interpretation). The other
gets the spec, the criteria and the figures, and tries to break the conclusion: is the agreement within
the uncertainty of the experiment *and* the discretisation error, is a fitted parameter being
"validated" against the data it was fitted to, would a simpler model explain it equally well.

Compare against experiments with uncertainty on both sides, and apply the criteria written in step 1.
A validation that fails is reported as failed, with what was learned.

### 7. Write up (Claude drafts, Gemini reviews)

Claude drafts the V&V README, notes and figure captions in the repo; Gemini reviews them against the
data for overclaiming and missing caveats. Decisions go in the decision log, so a later reader (or a
later model session) knows why a choice was made, not only what it was.

## Templates

Copy these into the place they describe; they are not live logs themselves.

| Template | Copy to | Use |
| --- | --- | --- |
| [problem-spec.md](templates/problem-spec.md) | `vv/phaseN/README.md` or `docs/specs/` | Step 1: question, scales, scope, criteria |
| [parameter-provenance.md](templates/parameter-provenance.md) | next to the material card, e.g. `materials/<card>.provenance.md` | Step 2: every candidate value, its source and its check |
| [model-log.md](templates/model-log.md) | `vv/phaseN/model-log.md` | All steps: who produced and who reviewed what, and decisions |
| [review-request.md](templates/review-request.md) | paste into the reviewing model | Steps 1, 3, 6, 7: a fresh-context review |

## Anti-patterns

- Asking the same model to write and then "double-check" its own work in the same conversation.
- Pasting one model's answer into the other and asking "is this right?", without the source or the spec.
- Accepting a literature value because both models quoted the same number: they may share a wrong source.
- Tuning a criterion after seeing the result, or quietly re-running until a test passes.
- Keeping parameters, decisions or results only in a chat history.
