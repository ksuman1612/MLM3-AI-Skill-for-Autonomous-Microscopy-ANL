"""TEST ONLY: the stateless mode's own command line, with the stub LLM of tests/stateless_stub_llm.py instead of Claude.

    python -m tests.stateless_stub_run <task> --mode stateless --port 7606

`factory.build_all --llm-stub` launches this in place of `python -m factory.loop`, to prove its subprocess wiring and candidate
collection without an LLM call. The stub's first draft is the hand-in skills/<task>.py; its second draft is broken."""
import sys
import tempfile
from pathlib import Path

from factory.modes import split_mode
from factory.modes.stateless import cli, knowledge, loop
from tests.stateless_mode_check import BROKEN
from tests.stateless_stub_llm import install


def main(argv):
    _, rest = split_mode(argv)
    good = (Path(__file__).resolve().parents[1] / "skills" / (rest[0] + ".py")).read_text(encoding="utf-8")
    install(loop, [f"A good first draft.\n\n```python\n{good}```\n", f"A faster attempt.\n\n```python\n{BROKEN}```\n",
                   "```general\n- stub run, no lesson\n```\n"])
    with tempfile.TemporaryDirectory() as tmp:                 # the stub's distill must not rewrite the mode's lessons
        knowledge.KNOW_DIR = Path(tmp) / "knowledge"
        return cli.main(rest)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
