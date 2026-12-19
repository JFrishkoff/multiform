# Spec: <short name of the question>

> Template from [docs/ai-workflow.md](../ai-workflow.md), step 1. Fill every section; write "none" rather
> than deleting one. Commit this before any production run.

- **Owner:** <human>
- **Drafted by / critiqued by:** <Claude | Gemini | human> / <the other one>
- **Date and status:** <YYYY-MM-DD>, <draft | agreed | superseded by ...>

## Question

What do we want to know, in one or two sentences, and what decision does the answer feed?

## Scales and regime

| | Value |
| --- | --- |
| Length scales (smallest resolved, largest modelled) | |
| Time scales / strain rates | |
| Strain range, temperature range | |
| Material and starting state (composition, grain size, texture) | |

## Mechanisms

- **In scope:** <e.g. {111}<110> slip, isotropic hardening, elasticity>
- **Out of scope, and why it is acceptable:** <e.g. twinning (high-SFE FCC), recrystallisation (cold, no anneal)>

## Model and codes

Codes and versions, constitutive models, coupling scheme, boundary conditions, and the main assumptions.

## Quantities of interest

The outputs that answer the question, each with how it is extracted (script, field, location, time).

## Acceptance criteria (written before results)

| ID | Quantity | Reference (analytical / benchmark / experiment, with source) | Criterion | Type |
| --- | --- | --- | --- | --- |
| CV-? | | | e.g. relative error < 1 % | code verification |
| SV-? | | | e.g. observed order within 0.2 of theory | solution verification |
| VAL-? | | | e.g. within experimental 2-sigma band | validation |

## Known risks and open questions

What could make the answer wrong, and what would change the plan.

## Critique and resolution

Points the reviewing model raised, and what was done about each (changed / rejected, with reason).
