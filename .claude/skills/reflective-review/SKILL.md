---
name: reflective-review
description: Use for the weekly review of repeat fixes (scheduled, Monday), or before writing the third fix in the same area within a few weeks. It finds the areas that keep needing fixes, names their structural cause, decides which structural changes to make, and proves each one in its own worktree before the owner agrees. For the project's lead Claude session only.
---

# Reflective review

A fix that lands in the same place for the third time is a symptom. In one week
combaero's 12 loop-temperature fixes each patched one iteration for a new loop
shape; the structural change replaced all of them and fixed a case none of them
had. This skill makes that review routine, and makes acting on it the lead
session's call, with the owner deciding on proof rather than on a proposal.

**Who runs it.** The project's lead Claude session. It picks what to follow up
on, and decides whether and how much another agent helps (implementation only,
never the review or the decision). That agent's cores count in the lead's share.

**The project's part.** Thresholds, labels, the log issue, examples of areas
and the commands of the proof stand in the project's `docs/REFLECTIVE_REVIEW.md`.
Read it first. If it is missing, write it before the first run: a proof without
named checks is an opinion. Where this skill gives a number, the project's wins.

## When

- **Weekly, Monday morning,** by a scheduled job in the lead session (see
  "Schedule").
- **Standing rule between runs:** before the 3rd fix in one area within a few
  weeks, stop, say so, and run steps 2-3 for that area.

## 1. Cheap check (every run)

- Find the last review's commit on the log issue (see "Decision log"); on the
  first run, use the last 7 days.
- List the `fix`, `perf` and `refactor` commits on `main` since then, and group
  them by **area**: a function, a subsystem, a step of the method; never a file
  (one large file can take almost every fix). Use the commit titles, bodies and
  diffs; one commit can count in two areas. A project without such commit types
  reads every commit that corrects an earlier result or rule.
- Where most repeat fixes happen inside one pull request, between review rounds,
  a squashed `main` hides them: count the rounds' confirmed findings as well, and
  corrected conclusions like corrected code.
- **A full review runs** when one area has 3 or more fixes since the last
  review, or there are 20 or more in total. Otherwise post "no review: counts"
  on the log issue and stop.

## 2. Full review

For each area over the threshold:
- the commits, one line each;
- whether they share a structural cause, and what it is (hidden state, a
  duplicated rule, an iteration patched per case, a guard stacked on a guard, a
  check that cannot see the fault). "No shared cause" is an answer;
- one structural proposal: a before/after diagram pair at the big-picture level,
  what it removes, and what it risks.

Publish the review as a private page (Artifact) and link it from the log issue.

## 3. Decide (the lead's call)

For each proposal, decide take, defer or decline, and log the reason. Take one
when:
- it removes the cause of repeat fixes, not just one more symptom;
- it can be proven with measurements the project already has;
- its size fits the week next to the open bugs, which come first.

Never re-propose a declined item unless new evidence has turned up; name that
evidence.

## 4. Prove it in its own worktree

One worktree and branch per item, from `origin/main`. The proof:
- **Reproducers:** every fix in the area, as a table: reference, `main`, this
  branch (does it pass, at what cost, with what error).
- **Independent checks** of anything derived or computed anew
  (`model-provenance`).
- **Constants:** every new constant gets its scan, plateau and binding test;
  every removed constant is listed.
- **Falsification:** each part of the change reverted once; the tests go red.
- **A/B against `main`** on the project's broad sweep, like for like. If a time
  is reported, agree a quiet window with the machine's other sessions first.
- **Independent review** by a fresh agent with a brief, not the author's
  conclusions; the verdict goes on the PR (`write-pr`).
- **What is not better** is stated in the PR, measured.

A proof that fails is a result: report the negative, close the draft, log it.

## 5. Two tiers

| tier | what | PR state | owner |
|---|---|---|---|
| **A** | confined to one area; removes hidden state or a duplicate; no change of behaviour or results | ready | merges it; the lead reports |
| **B** | the model or method, a default, what counts as solved or converged, architecture, a public interface | **draft** until the owner says yes | agrees afterwards, from the proof |

- The project names what "no change of results" is measured by.
- At most **2 tier-B drafts open** at a time. A third item waits.
- A tier-B draft that the owner declines is closed and logged with the reason.
- Bugs found while proving go through the normal route (measure, file, fix);
  they do not wait for the draft.

## Decision log

One open GitHub issue, titled `Reflective review log`. Each run adds one comment:
- the counts per area since the last review (and the commit it starts from);
- per proposal: taken, deferred or declined, with the reason and the PR;
- what happened to earlier taken items (merged, declined by the owner, failed
  proof).

No local paths in it (`write-pr`).

## Lessons go back

Each full review ends with one question: which lesson would have prevented these
fixes, and is it true in more than one project?
- **Yes:** a dated, signed entry in the lessons file of the shared skill where it
  would have helped, or as text to that skill's maintainer. The rule in
  its `SKILL.md` changes only if it was wrong or missing.
- **No:** the project's own rules.
- A lesson about this review itself (a threshold that never triggers, a proof
  that missed something) goes into this skill.
- Only what the project has released to the others.

The comment on the log issue names the entry, or says that there is none.

## Report to the owner

Phone-sized: areas over the threshold, what was taken and why, the PR links and
the page link. A run with nothing over the threshold sends nothing beyond the
log comment.

## Schedule

A session job (`CronCreate`), Monday morning, with the prompt "Run the
reflective-review skill". Session jobs end with the session and expire after
30 days: on the expiry notice, or when a new session takes over the work,
create the job again (check `CronList` first, so there is only one).
