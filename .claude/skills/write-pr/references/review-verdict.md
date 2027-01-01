# Review-verdict comments

One comment per independent review round, posted on the PR, so a later audit of
agent mistakes finds them on GitHub. Which changes need a review: CLAUDE.md of
the project.
- **First line:** that this is an independent review, round, the head SHA reviewed,
  the verdict (ready / not ready / ship), and how many bugs were confirmed.
- These comments are for audit: rounds and who found what belong here, not in the
  body. What a bug did to a user still comes before its cause.
- **Confirmed bugs:** each with its size and a reproducer a reader can rerun
  (inputs and the call, not a script path), and the fix with its measured result. A
  column or line says "What should have caught it": a check, not a wish. From
  round 2 on, say for each whether an earlier fix caused it or missed it.
- **Retracted:** claims the reviewer, or the PR body, made and then disproved,
  and why. They show where a reading went wrong.
- **Notes, not regressions:** known limits found on the way, with the issue
  filed for each.
- **Last line:** the tests run on the head, with their counts.
- Factual, no @-mentions, no pointers into local paths.
