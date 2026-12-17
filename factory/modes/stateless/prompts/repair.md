Repair the skill for the task `{task}`. This is iteration {iteration}.

## Attempts so far

{history}

{best_section}

## The version just tested (v{version})

```python
{code}
```

## What happened

{feedback}

Use the evidence: the check values come from the twin's ground truth, the log lines are what the skill printed, the
call summary is what it asked the microscope to do. Find the cause before changing code; change only what the
evidence supports. If the version just tested is worse than the best version, start again from the best version.
