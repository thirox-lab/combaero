# Reflective review: combaero's part

The procedure is the `reflective-review` skill, shared with other projects. This
file holds what is ours: it is read first, and its numbers win.

- **Commits that count:** `fix`, `perf` and `refactor` on `main`.
- **Areas** are functions or subsystems, never files: `solver.py` takes almost
  every fix. Examples: loop temperatures, choking of a duct, impingement gaps,
  the cold start, the orifice loss.
- **A full review runs** at 3 fixes in one area, or 20 in total, since the last.
- **Log issue:** labels `documentation`, `area:ci`, `agent:claude`.
- **Help:** Gemini may implement (`gemini-jobs` skill), never review or decide.

## The proof

| check | with |
|---|---|
| reproducers | every fix in the area: passes or steps, F and J errors in each row's scale |
| derivatives | analytic against finite differences, on a resolved network |
| broad sweep | `scripts/stress/run.py --families all --seeds 0:60`, serial, both sides alike; `summarize.py --compare` |
| validation | the scorecards, where the area feeds one |
| rounds | at most 5 (CLAUDE.md), then the owner decides |

**Tier A** ("no change of results"): stress outcomes and roots identical, F and J
within rounding. **Tier B** also covers a residual or Jacobian form, convergence
semantics and the public API.
