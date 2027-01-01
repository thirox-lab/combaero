# Gemini jobs: combaero's part

The procedure is the `gemini-jobs` skill, shared with other projects. This file holds what is ours, and wins where
the two differ. What Gemini itself follows is in [GEMINI.md](../GEMINI.md).

- **Claude alone schedules** Gemini's work here. Its cores come out of Claude's share: `pytest -n 2`,
  `PYTEST_XDIST_AUTO_NUM_WORKERS=2`, `CMAKE_BUILD_PARALLEL_LEVEL=2`.
- **Files:** the brief in `tmp/agent-inbox/brief_<job>.md`, the run's output beside it. `env -u VIRTUAL_ENV`
  before `agy`, or it installs into the main checkout.
- **The brief names** the head SHA and a worktree with its own venv (CLAUDE.md, "Working Practice"), and says "no
  ping".
- **An independent review** where CLAUDE.md asks for one is not Gemini's alone; its verdict goes on the PR.

Commands its permission list refuses in a form we tend to write:

| Not | But |
|---|---|
| `.venv/bin/pytest` | `.venv/bin/python -m pytest` |
| an absolute path to a script | run it from the worktree with a relative one |
| a built test binary | `ctest --test-dir build -R <name> --output-on-failure` |
| `cp` to keep a copy | commit first, `git checkout HEAD~1 -- <files>`, test, `git checkout HEAD -- <files>` |
