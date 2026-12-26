---
name: scientific-validation
description: Use before a release or when a change affects scientific results.
---

# Scientific validation

**Goal.** Claims about accuracy rest on published, repeatable evidence.

**Industry basis.** FAIR4RS, ACM artifact review, GA4GH benchmarking practice, ISO 15189 ideas on method validation, CAMI challenges for metagenomics.

## Standards

1. **Three kinds of data:** synthetic with planted truth, curated genomes with known arrays (CRISPRCasdb), and real metagenomes.
2. **Compare with established tools** such as MinCED, CRT, CRISPRDetect and metaCRAST, with versions and commands recorded.
3. **Report recall, precision and boundary accuracy** separately for coverage, read error, array length and repeat variation. One average hides failures.
4. **Tune on one set, report on another.**
5. **State the limits:** where the tool fails, and what was not tested.
6. Scores shown to users are calibrated or are labelled as uncalibrated.
7. The release archive (for example Zenodo) contains code version, data accessions, commands and raw results.

## Metrics and gates

| Metric | Gate |
|---|---|
| Recall and precision on the synthetic set | No drop from the last release |
| Exact spacer boundaries | Target set by the domain owner |
| Third party can repeat the report | Yes, from the published instructions |

## Checklist

**Status 2026-12-26**, change: reorganization and fixes F1, F3, F4, F5, F6, F9, F12, `--thread`. Ticked = proven for this change. Reset the boxes for the next change.

- [ ] The reference report was regenerated with this version. *Open: there is no reference report yet.*
- [x] Changes in results are explained in the release notes. *In `CHANGELOG.md`.*
- [x] Users are told if older results should be recomputed. *In `CHANGELOG.md`.*
