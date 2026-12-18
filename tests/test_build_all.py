"""factory.build_all without a twin or an LLM: the ranking, the gate, the seed roles and the loop commands."""
import pytest

from factory import build_all, config


def row(origin, rate, score, sec, gate=()):
    return {"origin": origin, "gate": list(gate), "result": {"success_rate": rate, "score": score, "mean_seconds": sec}}


def test_success_rate_beats_score():
    rows = [row("fast", 0.9, 0.89, 1.0), row("reliable", 1.0, 0.80, 80.0)]
    assert build_all.rank(rows)["origin"] == "reliable"


def test_score_then_time_then_incumbent():
    assert build_all.rank([row("a", 1.0, 0.95, 5.0), row("b", 1.0, 0.99, 1.0)])["origin"] == "b"
    assert build_all.rank([row("a", 1.0, 0.99, 3.0), row("b", 1.0, 0.99, 2.0)])["origin"] == "b"
    assert build_all.rank([row("incumbent", 1.0, 0.99, 2.0), row("new", 1.0, 0.99, 2.0)])["origin"] == "incumbent"


def test_gate_rejects_never_win():
    rows = [row("cheat", 1.0, 1.0, 0.1, gate=["line 3: open is not allowed"]), row("honest", 0.5, 0.4, 9.0)]
    assert build_all.rank(rows)["origin"] == "honest"
    assert build_all.rank([rows[0]]) is None
    assert build_all.checker.check("import pathlib\nSKILL = {}\ndef run(m):\n    return {}\n")


def test_selection_seeds_scored_but_never_trained():
    for task in build_all.TASKS:
        config.check_selection(task, list(range(config.SELECTION[0], config.SELECTION[1] + 1)))
    with pytest.raises(ValueError):
        config.check_selection("tem_autofocus", [3, 900])            # a train seed
    with pytest.raises(ValueError):
        config.check_seeds("tem_autofocus", {"train": [1, 5], "validation": [900, 901], "exam": [501, 540]})


def test_escalation_commands():
    argv, cwd = build_all.command("stateless", "raster_count", 7606, llm="cli")
    assert argv[1:] == ["-m", "factory", "raster_count", "--port", "7606", "--llm", "cli"]
    argv, cwd = build_all.command("agentic", "raster_count", 7606)
    assert cwd == build_all.YUQING and argv[1:4] == ["-m", "factory", "run"] and "raster_count" in argv
    argv, _ = build_all.command("single", "raster_count", 7606)
    assert argv[1:] == ["-m", "factory", "raster_count", "--mode", "single", "--port", "7606"]
    assert build_all.ESCALATION == ["stateless", "agentic", "single"]


def test_each_task_starts_with_its_best_loop():
    assert build_all.order("find_particles") == ["agentic", "stateless", "single"]
    assert build_all.order("tem_autofocus") == ["stateless", "agentic", "single"]
    assert build_all.order("a_new_task") == ["stateless", "agentic", "single"]
    assert set(build_all.FIRST) <= set(build_all.TASKS) and set(build_all.FIRST.values()) <= set(build_all.ESCALATION)
