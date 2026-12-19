# Review request (paste into the reviewing model, in a new conversation)

> Template from [docs/ai-workflow.md](../ai-workflow.md). Give the reviewer the artifact, the spec and the
> conventions, but not the author model's reasoning or chat history.

---

You are reviewing work on a computational materials modelling project. Another assistant and I wrote it.
Your job is to find what is wrong or unsupported, not to agree with it.

**What to review:** <spec | literature values | code diff | analysis and figures | write-up>
**Attached:** <the artifact: diff, file, figures, table>
**Spec and acceptance criteria:** <paste or attach the problem spec>
**Conventions that apply:** <e.g. sample frame x = RD, y = TD, z = ND; Bunge Euler angles in degrees;
passive orientation matrix (sample -> crystal); SI units; engineering vs true strain>

Please check, as relevant:
1. Physics: missing or wrong mechanisms, regime of validity, conservation, objectivity, sign and frame conventions.
2. Numerics: discretisation, time stepping and stability, tolerances, convergence evidence, boundary conditions.
3. Data: every number has a primary source with location; units and conditions match how it is used.
4. Tests and V&V: could each test fail if the code were wrong; are criteria applied as written; is any
   "validation" against data that was used for fitting.
5. Claims: anything stated more strongly than the evidence supports.

For each finding give: severity (blocking / should fix / minor), where it is, why it is a problem, and what
evidence would settle it. Say "I could not check this" rather than guessing. If you find nothing blocking,
say so plainly.
