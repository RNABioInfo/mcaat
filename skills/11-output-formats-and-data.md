---
name: output-formats-and-data
description: Use when changing any file MCAAT writes or reads back.
---

# Output formats and data

**Goal.** Other tools can read MCAAT output today and after the next release.

**Industry basis.** GFF3 specification (Sequence Ontology), FASTA conventions, JSON (RFC 8259) and JSON Schema, FAIR data principles.

## Standards

1. **An output file is an interface.** Changing a column, header or order is a breaking change.
2. Offer standard formats next to the readable report: FASTA for spacers and repeats, GFF3 where coordinates exist, JSON for the complete result.
3. **Stable order and stable names.** The same result gives the same bytes. Timestamps appear only in a header or metadata file.
4. **Record the origin** of each run in `parameters.json`: version, commit, all parameters, thread count and input checksums.
5. Escape strings correctly. Use `/` in paths, UTF-8 and LF line ends.
6. A rerun replaces its own output. It does not append to it.
7. Never write an empty file as if it were a result. State "0 found" and the reason.

## Files today

| File | Reader | Status |
|---|---|---|
| `CRISPR_Arrays_<n>.txt` | People, `detect-cas-genes`, `phage-curate` | Keep the format until a JSON replacement exists |
| `CAS_Systems_<n>.txt` | People | Free text |
| `ContiguousPaths.fasta` | Tools | FASTA |
| `parameters.json` | Tools | Needs version and checksums |
| `cycles.txt` | Internal | May change without notice |

## Metrics and gates

| Metric | Gate |
|---|---|
| Formats with a documented schema | 100% of public files |
| Standard files accepted by an independent parser | 100% |
| Read-back test (write → read → equal) | Exists for each format MCAAT reads |
