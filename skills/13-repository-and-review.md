---
name: repository-and-review
description: Use when branching, committing, opening or reviewing a pull request.
---

# Repository, review and governance

**Goal.** Every change can be understood, reviewed and reverted on its own.

**Industry basis.** Conventional Commits 1.0.0, Google engineering practices for code review, trunk-based development, OpenSSF best-practices badge.

## Branches and commits

1. Branches are short-lived (days), named `fix/…`, `feat/…`, `refactor/…`, and deleted after merging.
2. One logical change per commit. Moves are separate from edits, so that `git log --follow` works.
3. Commit message: `type(scope): summary` in the imperative, up to 72 characters. The body explains why. Example: `fix(pipeline): delete only files created by this run`.
4. No generated files or large data in Git. Existing large files stay out of new commits.

## Pull requests

1. Aim for less than 400 changed lines, excluding pure moves.
2. The description states the problem, the solution, how it was tested and any change in results.
3. At least one reviewer. The module owner reviews scientific changes.
4. The author merges after approval and green checks.

## Definition of done

- [ ] Code follows these standards.
- [ ] Tests added in `unit_test/`; full suite passes.
- [ ] Documentation and `CHANGELOG.md` updated.
- [ ] No unrelated change included.

## Files the repository needs

`CONTRIBUTING.md`, `SECURITY.md`, `CODEOWNERS`, issue and pull-request templates.

## Metrics and gates

| Metric | Gate |
|---|---|
| Direct pushes to the main branch | 0 |
| First review response | ≤ 2 working days |
| Branches without a commit for 90 days | Reviewed and closed |
