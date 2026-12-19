# Parameter provenance: <material / card name>

> Template from [docs/ai-workflow.md](../ai-workflow.md), step 2. One row per candidate value, including the
> ones that were rejected. A value moves into the material card only when its status is `verified`.

- **Material card:** `materials/<card>.yaml`
- **Literature sweep by / checked by:** <Gemini | Claude | human> / <...>

| Parameter | Value | Units | Conditions (T, rate, state) | Source (full citation, DOI) | Where in source | Found by | Status | Checked by, date | Notes |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C_11 | | Pa | | | Table ? | Gemini | unverified | | |
| xi_0 (CRSS) | | Pa | | | Fig. ? (digitised by eye) | Gemini | unverified | | |

**Status values:** `unverified` (a model or a secondary source quoted it), `verified` (a human or the
checking model opened the primary source and confirmed value, units and conditions), `assumed` (not in
any source; chosen, with the reason in Notes), `rejected` (with the reason in Notes).

**Plausibility checks done:** <e.g. Born stability of C_ij; CRSS x Taylor factor vs measured yield stress;
hardening sign and magnitude; consistency between sources>

**Digitised data:** <figure, method (by eye / tool + calibration points), estimated reading error>
