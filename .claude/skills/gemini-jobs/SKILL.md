---
name: gemini-jobs
description: Use when giving work to Gemini (the Antigravity CLI, agy), checking its quota, continuing or reading one of its runs, or handling a permission it asks for.
---

# Gemini jobs

Gemini is a helper that runs without a person in front of it. A project's lead
session decides what it gets, when, and with how many cores; the owner starts
none, so nothing is done twice. The project's `GEMINI.md` holds the rules Gemini
itself follows; this skill is the side that sends the work.

**One account for all projects.** Its quota is shared, and two large jobs at once
ran it dry. So: one large job at a time over all projects. Before one, tell the
other lead sessions what and for how long, and see whether one is running.

`agy` needs the network and its own credentials: run it outside the sandbox.

**The project's own part** (where briefs lie, which form of a command its
permission list takes) is in its `docs/GEMINI_JOBS.md`, where it has one.

## Before a job

1. **Quota:** `agy -p "/usage" --output-format json`. Costs no tokens; gives what
   is left and the reset time of the weekly and the 5-hour limit. Gemini cannot
   see its own quota.
2. **Cores:** its use counts in the share of the project that sends the job. Write
   the number into the brief, as the commands take it (`pytest -n 2`, `make -j2`).
3. **Overlap:** nothing that touches code in an open pull request or in another
   agent's hands. Stack it or wait.

**Good at:** a second read of a pull request or a study, clear-cut bugs,
refactoring behind tests it writes first, screening many files or documents.
**Keep for yourself:** open design questions, new constants, conclusions.

**A cold reader** for texts (2027-01-01): given pull request texts and six questions
(what is it about, what was wrong, whose results change, which words mean nothing to
you, which sentence is hardest, 0 to 10) it scored an old text 2 and its rewrite 6,
and named the places. A local 7B model gave both 8 and understood "every word": too
weak to judge. Who wrote a text does not judge it: Gemini reads Claude's, Claude
Gemini's. The questions are in the `write-pr` skill ("A cold read").

**Reading only, it has found what two others missed** (combaero, 2027-01-01): asked
to work the algebra of a kernel itself and to give numbers for every error, with no
shell and no cores, it found four faults in code that had passed its author's tests
and a reviewer's runs, and refuted the argument a fix rested on. Each took one
short script to confirm. Name the claim to attack, and ask for cases with numbers.

**Not to it:** data its project has not released, what a blind test hides, papers
under copyright unless the owner agreed. It is an outside service.

## The brief

One file, complete in itself, since a resume can lose earlier messages:
- the goal, the issue or pull request and the version; what is out of scope;
- "done when", with the exact checks and the numbers to report;
- the working copy and branch, its own environment, the core limit, and who opens
  the pull request;
- "Report what you did not run. On a refused command, stop and name the rule you
  need."

For a review, give the code and the goal, not your conclusion.

Its permission list matches the form of a command: a relative path where a rule
has one, `python -m pytest` and not the script. Write the commands into the brief
in the form that is allowed.

A job that only reads: `--mode plan`, and "no shell, built-in tools only" in the
brief.

## Running it

    agy -p "Read <brief> and do it." --output-format json > out.json 2> err.txt

- In the background. A round takes minutes to 3 hours.
- **What lies outside the project** it opens only with `--add-dir <folder>`, for that
  run alone; the owner's settings stay as they are. The shared skills:
  `--add-dir` with the folder of this repository. It does not load them by itself,
  so name the file to read in the brief. The flag may allow writing there too: say
  "change nothing" for it, and give the smallest folder that does (one document's,
  not the library).
- **A fresh conversation per job.** Keep its `conversation_id` with the brief;
  continue with `agy -r <id> -p "..."`.
- **Never resume a conversation of the owner's,** in the terminal or on the web
  page, and never use `--continue`. Two writers fork its history, and Gemini then
  answers from the old branch.

## Reading the result

| the run shows | it means |
|---|---|
| `status: SUCCESS`, empty `response`, or one that stops in the middle | something was refused: see `denied_actions` (`read_file`: a file outside the project) and the error file |
| a quota error | wait for the reset time in the error file, then resume the same id |
| progress lines and no report | it stopped early: read the state of its working copy before resuming |

Then, before anything reaches the owner:
- **Measure every claim again.** "Fixed" has been used for a smaller error and for
  an unchanged slowdown; "root cause" for an explanation nobody tested. A constant
  it picked needs its scan (`model-provenance`). Savings are estimated too high.
- **Look for what it changed unasked,** above all in tests.
- A review by someone else where the project asks for one.

## When it needs a permission

Nobody but the owner edits Gemini's settings, and a refusal is not worked around.

1. **Gemini stops** and reports the command, what it is for, and what it would do
   without it.
2. **The lead session screens it.** Not needed, or an allowed command does the
   same: answer that and resume.
3. **Otherwise ask the owner** in one short message: the exact rule, as narrow as
   the task allows; why; what it would allow beyond the task; your recommendation.
4. **The owner decides and edits the settings.** A run reads them at its start:
   resume after the edit. On a no, change the task or do that part yourself.
