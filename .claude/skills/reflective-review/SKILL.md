---
name: reflective-review
description: Use for the weekly review of repeat fixes (scheduled, Monday), or before writing the third fix in the same area within a few weeks. It finds the areas that keep needing fixes, names their structural cause, decides which structural changes to make, and proves each one in its own worktree before the owner agrees. Claude only; Gemini does not run it.
---

# Reflective review

A fix that lands in the same place for the third time is a symptom. In one week
12 loop-temperature fixes each patched one iteration for a new loop shape; the
structural change (#1527) replaced all of them and fixed a case none of them
had. This skill makes that review routine, and makes acting on it my call,
with the owner deciding on proof rather than on a proposal.

**Who runs it.** Claude only. I pick what to follow up on, and I decide
whether and how much Gemini helps (implementation only, never the review or the
decision). Its use counts in my core share.

## When

- **Weekly, Monday morning,** by a scheduled job in my session (see
  "Schedule").
- **Standing rule between runs:** before I write the 3rd fix in one area within
  a few weeks, I stop, say so, and run steps 2-3 for that area.

## 1. Cheap check (every run)

- Find the last review's commit on the log issue (see "Decision log"); on the
  first run, use the last 7 days.
- List the `fix`, `perf` and `refactor` commits on `main` since then, and group
  them by **area**: a function or subsystem, never a file (`solver.py` takes
  almost every fix). Use the commit titles, bodies and diffs; one commit can
  count in two areas.
- **A full review runs** when one area has 3 or more fixes since the last
  review, or there are 20 or more in total. Otherwise post "no review: counts"
  on the log issue and stop.

## 2. Full review

For each area over the threshold:
- the commits, one line each;
- whether they share a structural cause, and what it is (hidden state, a
  duplicated rule, an iteration patched per case, a guard stacked on a guard);
- one structural proposal: a before/after diagram pair at the big-picture level,
  what it removes, and what it risks.

Publish the review as a private page (Artifact) and link it from the log issue.

## 3. Decide (my call)

For each proposal, decide take, defer or decline, and log the reason. Take one
when:
- it removes the cause of repeat fixes, not just one more symptom;
- it can be proven with measurements this repo already has (reproducers,
  stress A/B, Jacobian sweeps, validation scores);
- its size fits the week next to the open bugs, which come first.

Never re-propose a declined item unless new evidence has turned up; name that
evidence.

## 4. Prove it in its own worktree

One worktree and branch per item, from `origin/main` (CLAUDE.md "Working
Practice"). Proof is the #1527 standard:
- **Reproducers:** every fix in the area, as a table: reference, main, this
  branch (passes or steps, F and J errors in each row's scale).
- **Exactness:** analytic derivatives checked against finite differences
  (`model-provenance`).
- **Constants:** every new constant gets its scan, plateau and binding test;
  every removed constant is listed.
- **Falsification:** each part of the change reverted once; the tests go red.
- **Stress A/B against main:** `scripts/stress/run.py --families all --seeds
  0:60`, serial like-for-like. Ask kitoki for a timing window first.
- **Independent review** by a fresh agent with a brief, not my conclusions;
  the verdict goes on the PR (`write-pr`). The 5-round limit applies.
- **What is not better** is stated in the PR, measured.

A proof that fails is a result: report the negative, close the draft, log it.

## 5. Two tiers

| tier | what | PR state | owner |
|---|---|---|---|
| **A** | confined to one area; removes hidden state or a duplicate; no behaviour change (stress outcomes and roots identical; F and J within rounding) | ready | queues it; I report |
| **B** | physics, a default, a residual or Jacobian form, convergence semantics, solver architecture, public API | **draft** until the owner says yes | agrees afterwards, from the proof |

- At most **2 tier-B drafts open** at a time. A third item waits.
- A tier-B draft that the owner declines is closed and logged with the reason.
- Bugs found while proving go through the normal route (measure, file, fix);
  they do not wait for the draft.

## Decision log

One open GitHub issue, titled `Reflective review log`, labels
`documentation`, `area:ci`, `agent:claude`. Each run adds one comment:
- the counts per area since the last review (and the commit it starts from);
- per proposal: taken, deferred or declined, with the reason and the PR;
- what happened to earlier taken items (merged, declined by the owner, failed
  proof).

No local paths in it (`write-pr`).

## Report to the owner

Phone-sized: areas over the threshold, what I took and why, the PR links and
the page link. A run with nothing over the threshold sends nothing beyond the
log comment.

## Schedule

A session job (`CronCreate`), Monday morning, with the prompt "Run the
reflective-review skill". Session jobs end with the session and expire after
30 days: on the expiry notice, or when a new session takes over the work,
create the job again (check `CronList` first, so there is only one).
