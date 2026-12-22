---
name: dependabot-weekly
description: Use for the weekly Dependabot round (scheduled Sunday afternoon, catch-up Monday), or when asked to merge Dependabot PRs. Runs the security housekeeping, queues the green PRs in waves, and fixes or reports the rest.
---

# Weekly Dependabot round

Dependabot opens its weekly PRs on **Sunday at about 11:05 UTC**
(`.github/dependabot.yml`: uv at the root, npm in `gui/frontend`, GitHub
Actions). The owner has asked me to check them and merge them each week. The
procedure lives in `docs/RELEASING.md` ("Dependabot", "Dependency floors")
and in `scripts/bulk_merge_safe.sh`; this skill is the weekly routine around
them.

## When

- **Sunday afternoon**, after Dependabot's run and its CI.
- **Monday morning catch-up:** if Sunday's run did not happen or left PRs open.
  A run with no open Dependabot PRs still does step 1, then stops.

## 1. Before

- Fast-forward the main checkout (`git merge --ff-only origin/main`): the
  script runs from it.
- List the open PRs: `gh pr list -R thirox-lab/combaero --author
  app/dependabot`. `gh` and pushes need the sandbox off.

## 2. Housekeeping and the safe PRs

Run `scripts/bulk_merge_safe.sh` in the background. It waits for CI and the
queue (up to about 90 min per wave). It:
- checks every floor against OSV and `pnpm audit` on the frontend lock
  (reported, not a gate);
- queues the safe PRs (grouped, minor and patch) in waves, one per lock file;
  a stale lock is rebased by `@dependabot rebase`, never `gh pr update-branch`;
- skips a PR whose checks failed or whose pins disagree, and says why.

Act on what it reports:
- **A floor with an advisory:** raise it to the first fixed release that
  passes the suite, in a PR (`docs/RELEASING.md`, "Dependency floors").
- **`pnpm audit --prod` finds an advisory:** `pnpm update --depth Infinity
  <pkgs>` in the sandbox, in a PR. A dev-only advisory is reported and fixed
  when the fix is a minor bump.

## 3. Major bumps

Read the release notes' breaking changes against our use of the package
(grep the repo for the APIs they name).
- CI green, and nothing we use is removed or changed in meaning: queue it with
  `scripts/bulk_merge_safe.sh --major <PR>`.
- Otherwise, report it with the reason, and the fix it needs.

## 4. A PR whose CI fails

Find the cause. Never push to a Dependabot branch: it stops Dependabot's own
rebases.
- **Small fix** (a lint rule, a type, a changed default, a pinned test value
  that moved within its stated tolerance): open a PR with the bump and the fix
  together, labels `bug` or `enhancement` plus the area plus `agent:claude`,
  and close the Dependabot PR with a link to it. A pinned value that moves
  beyond its tolerance is a finding: measure it and file it
  (CLAUDE.md "Validation policy").
- **Anything larger:** report it, and leave the PR open.

## 5. After

- Wait for the queue's result; check that every queued PR merged.
- Fast-forward the main checkout again.
- Report to the owner in a few lines: merged, held (with reason), housekeeping
  findings and their PRs. A round with nothing to do sends nothing.

## Schedule

Two session jobs (`CronCreate`): Sunday afternoon and Monday morning, each
with the prompt "Run the dependabot-weekly skill". Session jobs end with the
session and expire after 30 days: on the expiry notice, or when a new session
takes over the work, create them again (check `CronList` first, so there is
one of each).
