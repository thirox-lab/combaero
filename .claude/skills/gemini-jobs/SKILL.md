---
name: gemini-jobs
description: Use when giving combaero work to Gemini (the Antigravity CLI, agy), checking its quota, continuing or reading one of its runs, or handling a permission it asks for.
---

# Gemini jobs

Claude alone schedules Gemini's work on combaero: which task, when, with how many cores. The owner starts none, so nothing is done twice. [GEMINI.md](../../../GEMINI.md) holds the rules Gemini itself follows; this skill is the side that sends the work.

`agy` needs the Bash sandbox disabled (network and its own credentials).

## Before a job

1. **Quota:** `agy -p "/usage" --output-format json`. No tokens spent; it gives the fraction left and the reset time of the weekly and the 5-hour limit. Gemini cannot see its own quota. One large job at a time: two together ran it dry.
2. **Cores:** Gemini's share comes out of Claude's. Write the number into the brief (`pytest -n 2`, `PYTEST_XDIST_AUTO_NUM_WORKERS=2`, `CMAKE_BUILD_PARALLEL_LEVEL=2`).
3. **Overlap:** no task that touches code in an open PR or in another agent's hands. Stack it or wait.

What it is good at: a second read of a PR, clear-cut bugs, refactoring behind a safety net it writes first, screening many files. Keep open design questions and new constants for yourself.

## The brief

One file in `tmp/agent-inbox/`, complete in itself, since a resume can lose earlier messages:
- the goal, the issue or PR, and the head SHA; what is out of scope;
- "done when", with the exact checks and the numbers to report;
- the worktree and branch (own venv), the core limit, and who opens the PR;
- "Report what you did not run. No ping. On a refused command, stop and name the rule you need."

For a review, give the code and the goal, not your conclusion.

Commands that its permission list refuses in a form we tend to write:

| Not | But |
|---|---|
| `.venv/bin/pytest` | `.venv/bin/python -m pytest` |
| an absolute path to a script | run it from the worktree with a relative one |
| a built test binary | `ctest --test-dir build -R <name> --output-on-failure` |
| `cp` to keep a copy | commit first, `git checkout HEAD~1 -- <files>`, test, `git checkout HEAD -- <files>` |

A job that only reads: `--mode plan`, and "no shell, built-in tools only" in the brief.

## Running it

```bash
env -u VIRTUAL_ENV agy -p "Read tmp/agent-inbox/brief_<job>.md and do it." --output-format json > tmp/agent-inbox/gemini_<job>_out.json 2> tmp/agent-inbox/gemini_<job>_err.txt
```

- Run it in the background. A round takes minutes to 3 hours.
- **A fresh conversation per job.** Keep its `conversation_id` with the brief; continue with `agy -r <id> -p "..."`.
- **Never resume a conversation of the owner's,** in the terminal or on the web page, and never use `--continue`. Two writers fork its history, and Gemini then answers from the old branch.

## Reading the result

| The run shows | It means |
|---|---|
| `status: SUCCESS`, empty `response` | a command was refused: see `denied_actions` and the `.err` file |
| a quota error | wait for the reset time in the `.err` file, then resume the same id |
| progress lines and no report | it stopped early: read `git status` in its worktree before resuming |

Then, before anything reaches the owner:
- **Re-measure every claim.** "Fixed" has been used for a smaller jump and for an unchanged slowdown; "root-caused" is an explanation. A constant it picked needs its scan (CLAUDE.md). Savings are estimated too high.
- **Check what it changed unasked,** above all in tests and test harnesses.
- An independent review where CLAUDE.md asks for one, with the verdict on the PR, and at most 5 rounds.

## When it needs a permission

Neither agent edits Gemini's settings, and nothing is granted by working around a refusal.

1. **Gemini stops** and reports the command, what it is for, and what it would do without it. It tries nothing else on its own.
2. **Claude screens it.** Is it needed for the task? Does an allowed command do the same? If so, answer that and resume; the owner need not hear of it.
3. **Otherwise ask the owner,** in one short message: the exact rule to paste, as narrow as the task allows; why; what it would let Gemini do beyond the task; your recommendation.
4. **The owner decides and edits the settings.** A headless run reads them at its start, so resume after the edit. On a no, change the task or do that part yourself.
