---
name: supply-chain-and-security
description: Use when adding or updating a dependency, handling untrusted input, or publishing an artifact.
---

# Supply chain and security

**Goal.** We know what we ship, and hostile input can at most make a run fail.

**Industry basis.** OpenSSF Scorecard, SLSA, NIST SSDF (SP 800-218), CycloneDX and SPDX, SEI CERT C++, CWE Top 25.

## Dependencies

1. Add a dependency only when it saves more than it costs. Record its purpose and licence.
2. Pin versions. Submodules by commit, FetchContent by tag or, better, commit hash.
3. Do not edit code under `libs/`. Put changes upstream or in a documented patch.
4. Check licences. MCAAT and MEGAHIT are GPL-3.0; new dependencies must be compatible.
5. Update dependencies at least every quarter, automatically proposed and tested.
6. Each release contains an SBOM and third-party licence notices.

## Input and secrets

1. Reads, graphs, HMM files and settings are untrusted. Check sizes and bounds before use.
2. Do not build shell commands from user values.
3. No secrets in the repository. No personal paths, names or data in examples.
4. No network access while MCAAT runs.

## Reporting

`SECURITY.md` names a private contact. Confirm within 5 working days; fix high-severity issues within 30 days.

## Metrics and gates

| Metric | Gate |
|---|---|
| Known high or critical vulnerabilities at release | 0 |
| Dependencies without a pinned version | 0 |
| Release without SBOM | 0 |
| Parsers of external files with a malformed-input test | 100% |
