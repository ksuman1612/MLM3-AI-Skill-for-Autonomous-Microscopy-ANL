"""A stub for the stateless mode's LLM client, so the loop can be driven end to end without an API call.

It answers from a fixed list of replies instead of asking Claude: reply 1 for the draft, reply 2 for the first
repair, and so on. The last reply is repeated if the loop asks for more. Nothing here is imported by the loop.
"""
from __future__ import annotations

from factory.modes.stateless.llm import _Base


class StubLLM(_Base):
    """Same surface as ClaudeLLM: route, calls, complete(system, content, tag), stats()."""

    def __init__(self, replies, log_path):
        super().__init__(log_path)
        self.replies = list(replies)
        self.route = "stub (no API call)"
        self.tags = []

    def complete(self, system: str, content: list, tag: str) -> str:
        self.tags.append(tag)
        reply = self.replies[min(self.calls, len(self.replies) - 1)]
        self._record(tag, {"input": 0, "output": 0, "cache_read": 0, "cache_write": 0}, 0.0, "end_turn", "stub")
        return reply


def install(loop_module, replies):
    """Make the mode's loop build a StubLLM; returns the stub once the loop has created it."""
    made = []

    class _Factory(StubLLM):
        def __init__(self, model, effort, max_tokens, log_path):
            super().__init__(replies, log_path)
            made.append(self)

    loop_module.ClaudeLLM = loop_module.ClaudeCLI = _Factory     # whichever backend --llm picks
    return made
