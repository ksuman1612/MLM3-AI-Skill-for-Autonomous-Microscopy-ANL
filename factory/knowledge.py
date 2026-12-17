"""The knowledge base: lessons that one run leaves for the next (after Suman Kumari's and Tugba Isik's factories)."""
import re

from .config import KNOWLEDGE

LEARN = """The factory run for the task `{task}` has ended. Do not write a skill now. Propose new versions of the two lesson files, so that the
next run on this microscope needs fewer attempts.

# What happened
{history}

# Current general lessons
{general}

# Current lessons for {task}
{own}

Rules: keep what is still true, correct what this run showed to be wrong, merge instead of appending. General lessons must help on any
task. Never write seed numbers or values that describe only one start. Mark what no passing run has confirmed with "(unconfirmed)". At
most 40 lines per file. Answer with exactly two blocks, ```general and then ```task."""


def read(task):
    """(general lessons, lessons for this task); empty text where a file does not exist"""
    files = (KNOWLEDGE / "general.md", KNOWLEDGE / "tasks" / (task + ".md"))
    return tuple(f.read_text(encoding="utf-8") if f.is_file() else "" for f in files)


def section(task):
    """The part of the prompt with the lessons."""
    texts = [t.strip() for t in read(task) if t.strip()]
    return "\n# Lessons from earlier runs\nMeasurements of your own override them.\n\n" + "\n\n".join(texts) + "\n" if texts else ""


def question(task, history):
    general, own = read(task)
    return LEARN.format(task=task, history=history, general=general or "(none)", own=own or "(none)")


def proposals(reply):
    """{'general': text, 'task': text} from the LLM's reply"""
    return {k: v.strip() + "\n" for k, v in re.findall(r"```(general|task)\n(.*?)```", reply, re.S)}
