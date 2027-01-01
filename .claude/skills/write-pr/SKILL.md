---
name: write-pr
description: Use when writing or editing a pull request title, body or comment, or an independent review's verdict on a pull request.
---

### Title Rules
- It names the effect in words a user knows, not the function that changed.
- Conventional Commits, under 72 chars, scope in parens. The type list is open:
  `feat`, `fix`, `refactor`, `perf`, `chore`, `docs`, `test`, `ci`; a project may add its own (CLAUDE.md).

### The reader
Someone who uses the software or looks it up in two years. They have the public
repository and nothing else: not your session, not its history, not the names of
things inside the code. **This holds for the whole text,** not for its first half.

- **Say first what it is about,** in two or three plain sentences: what this part
  does in the real world, what was wrong or unknown, what it means for a user. Then
  the change.
- **Effects before mechanisms.** "Ducts that widen passed up to 11 % too much flow",
  then how it is mended.
- **Names from the code:** a public call or option comes with what it does, and by its
  exact name where a user would use it. Helpers, constants and internal flags stay
  out. If a maintainer needs one, it stands in brackets behind the plain words.
- **The field's own words, not ours.** A user knows "derivative", "cross-section",
  "choked", "total pressure", "initial guess". They do not know what we call a
  "march", a "row", a "fade", "held" or "the stand-in". An abbreviation, a symbol or
  a test case's name is explained the first time, or written out.
- **One step per sentence.** A mechanism packed into one clause ("it counts only by
  what it has over what the section took too much") is understood by nobody else.
- **Every number has its unit, its basis and its conditions,** in tables and in the
  evidence too: relative or absolute, against what, over what. "0.02 % off in heat at
  50 Pa, against a run with a limit of 1e-15 kg/s", not "2e-4 off at 1e-8". Compare
  with the last release, not with a state only the developers had.
- **Leave out what a reader cannot open or use:** private repositories and skills,
  other sessions and projects, "our side" and "their side", local or untracked paths,
  rounds of review, who found what, versions that never reached `main`. If one
  matters, write what it means. A dead end stays only when someone might try it again,
  as "why not simply ...", not as a story.
- **The same for issues.** An issue that is answered gets the answer on top of its
  text and a title that still fits; the steps stay in the comments.

**Before posting, go through the text and mark:**
1. every name in backticks, every abbreviation, every `#N`: explained where it first
   stands, or deleted;
2. every number and table column: unit and basis;
3. whose results change and by how much, and what users must do, even if it is "No
   action needed";
4. every sentence you had to read twice: split.

You cannot unlearn your own code, so for a change that users notice let another model
read it cold: `references/cold-read.md`.

| Written for ourselves | For a reader |
|---|---|
| "A record of the CFD check on #1677. `gemini-jobs` is a shared skill now, the copy here is exact." | "Impingement cooling blows jets through a perforated plate into a narrow gap. In three of 42 test cases the first rows ran backwards. This adds the study that asked whether the law for the holes is to blame: it is not." |
| "It is the heated duct's march; `_IsentropicAreaChange` is gone." | "Friction is now computed in every section along a duct that widens or narrows, and no longer once for the mean section." |

### Tone & General Rules
- Be direct and high-signal. No conversational fluff, boilerplate templates, or
  statements like "All tests pass".
- Write for the final squash commit -- ignore WIP commits and review
  iterations. Branch protection means the PR body IS the permanent record.
- Size the body to blast radius, not to commit type. A one-line `docs:` change
  to the release process earns more explanation than a large `feat:` nothing
  depends on yet. Anything touching release, publish, or packaging machinery is
  never "just a chore".
- End with the required attribution footer: the authoring agent's own footer
  (Claude Code: the attribution lines from the session; Gemini: GEMINI.md).
- Label the PR: one type, at least one area, and the author's `agent:` label
  (CLAUDE.md of the project). The same applies to issues.
- **A PR that resolves an issue says so in its BODY, as `Fixes #N`** (or
  `Closes #N`), one line per issue, so GitHub closes it on merge. The
  squash commit takes the PR title and body: a `Fixes #N` only in a
  commit message, or `(#N)` in the title, closes nothing. A PR that only touches an
  issue (a partial fix, a follow-up, a test) names it without the keyword ("Part
  of #N", "See #N"), so it is not closed early. After the merge, check that each
  `Fixes` issue closed.
- **A PR on top of another stays a draft** until the one below is merged and its own
  base is `main`. Ready before that, it can be merged into the other's branch and
  never reach `main`. After the merge,
  check that the commit is on `main`.

### Standard PR Body Structure
For everyone, in this order:
1. **What it is about:** two or three sentences (see "The reader").
2. **What changes for users:** short bullets: whose results change and by how much;
   new, changed or removed calls and options by exact name; what users must do ("No
   action needed" is an answer).

The technical part, below that and only as long as needed, for the same reader:

3. **How, and decisions:** edge cases, non-obvious implementation details, why not
   the obvious alternative.
4. **Not changed:** what you deliberately left alone, and why -- a tag not
   moved, a name not renamed, a deprecation kept. Omit when there is nothing.
5. **Artifacts (include only when relevant):**
   - **Measurement / evidence:** the numbers that justify the change --
     validation scorecard, MAE, analytic-vs-FD agreement, a falsification
     result, coverage instantiation counts. A physics, solver or correlation
     change without one is unfinished; see the `model-provenance` skill.
   - **Architecture / flow:** minimal Mermaid diagram for new state machines or
     inter-service flows.
   - **UI / visual:** table with `Before` and `After` screenshot columns.
   - **Performance:** table comparing target-branch baseline against this branch.
   - **API / contract:** short snippet of a new or changed public call, with what
     it returns and what every part shown means.
6. **Housekeeping** for the repository or its agents that rides along: one line at
   the end, "no effect on users". More than that is a pull request of its own.

### What not to claim
- State what you measured. State separately what you did NOT verify, and why.
  An untested path named in the PR is cheap; one discovered during a release is
  not.
- After the last change of code, rerun what the numbers come from and read the
  body against it. "None", "every" and "only" cover what the loop covered, and
  the body names that (`attack-first`, section 3).
- A negative result, reported, is a good outcome. Never widen a tolerance, drop
  a case, or tune against the score to make a PR look clean.

### Review verdicts
A comment with an independent review's verdict has its own form:
`references/review-verdict.md`.

### High-Risk / Architecture Changes (Exception)
Expand into an RFC-style write-up -- problem statement, alternatives considered,
failure modes, rollout and rollback -- when the change removes or renames public
API, alters a physics closure or a residual form, changes release or packaging
behaviour, or carries high regression risk.
