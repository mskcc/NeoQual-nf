"""Resolved time/memory of the joint PhyloWGS fit vs the single-sample one.

The joint fit must ask for 2x the single-sample time (spec 5.2) while never exceeding the
7-day cmobic_cpu limit on ANY attempt (spec 7.7), and the single-sample selectors must keep
the values they had before multisample mode existed.

The runtime path cannot be checked locally beyond `time`: the local executor refuses a task
whose memory exceeds the machine's RAM, and the test profiles cap resources, so a stub run
shows the capped values. This test therefore reads `nextflow config` and evaluates the
resolved closures itself for attempts 1..3. The closure grammar is deliberately tiny and
ANY expression it does not understand raises, so a changed config cannot pass silently.
"""

import re
import shutil
import subprocess

import pytest

REPO = __import__("pathlib").Path(__file__).resolve().parents[2]

JOINT_PY = r".*PHYLOWGS_JOINT:PHYLOWGS_MULTIEVOLVE"
JOINT_GO = r".*PHYLOWGS_JOINT:PHYLOWGS_MULTIEVOLVEGO"
SINGLE_PY = "PHYLOWGS_MULTIEVOLVE"
SINGLE_GO = "PHYLOWGS_MULTIEVOLVEGO"


def _nextflow_config(profile):
    exe = shutil.which("nextflow")
    if exe is None:
        pytest.skip("nextflow not on PATH (this check is then NOT run: see the task report)")
    out = subprocess.run(
        [exe, "config", "-profile", profile],
        cwd=REPO, capture_output=True, text=True, timeout=600,
    )
    assert out.returncode == 0, out.stderr
    return out.stdout


def _selector_blocks(config_text):
    """{selector name -> {key -> raw value}} for every withName block, one nesting level."""
    blocks = {}
    current, depth = None, 0
    for line in config_text.splitlines():
        stripped = line.strip()
        match = re.match(r"^withName:'?([^'{\s]+)'?\s*\{$", stripped)
        if match and depth == 0:
            current, depth = match.group(1), 1
            blocks.setdefault(current, {})
            continue
        if current:
            depth += stripped.count("{") - stripped.count("}")
            if depth <= 0:
                current = None
                continue
            kv = re.match(r"^(\w+)\s*=\s*(.+)$", stripped)
            if kv:
                blocks[current][kv.group(1)] = kv.group(2).strip()
    return blocks


def _hours(expr, attempt):
    """Evaluate a Nextflow duration/memory expression. Units: h -> hours, GB -> gigabytes."""
    expr = expr.strip()
    literal = re.fullmatch(r"'(\d+)([dh])'", expr) or re.fullmatch(r'"(\d+)([dh])"', expr)
    if literal:
        return int(literal.group(1)) * (24 if literal.group(2) == "d" else 1)
    body = expr
    if body.startswith("{") and body.endswith("}"):
        body = body[1:-1].strip()
    body = re.sub(r"\[([^\[\]]+)\]\.min\(\)", r"min(\1)", body)
    body = re.sub(r"(\d+)\.h\b", lambda m: str(int(m.group(1))), body)
    body = re.sub(r"(\d+)\.GB\b", lambda m: str(int(m.group(1))), body)
    body = body.replace("task.attempt", str(attempt))
    if not re.fullmatch(r"[\d\s*+,()minax.]+", body):
        raise AssertionError(f"unsupported resource expression {expr!r} (reduced to {body!r})")
    return eval(body, {"__builtins__": {}}, {"min": min, "max": max})  # noqa: S307 - grammar checked above


@pytest.fixture(scope="module")
def blocks():
    return _selector_blocks(_nextflow_config("test_multisample"))


def test_joint_python_time_is_capped_at_seven_days(blocks):
    assert JOINT_PY in blocks, f"joint selector missing; found {sorted(blocks)}"
    expr = blocks[JOINT_PY]["time"]
    # 2 x 120.h = 240.h would exceed the 7-day limit, so every attempt asks for 168.h
    assert [_hours(expr, a) for a in (1, 2, 3)] == [168, 168, 168]


def test_joint_go_time_and_memory(blocks):
    assert JOINT_GO in blocks, f"joint go selector missing; found {sorted(blocks)}"
    # 2 x 72.h per attempt, capped at 168.h
    assert [_hours(blocks[JOINT_GO]["time"], a) for a in (1, 2, 3)] == [144, 168, 168]
    # 2 x 40.GB per attempt (S doubles the trees held in RAM)
    assert [_hours(blocks[JOINT_GO]["memory"], a) for a in (1, 2, 3)] == [80, 160, 240]


def test_single_sample_selectors_unchanged(blocks):
    assert [_hours(blocks[SINGLE_PY]["time"], a) for a in (1, 2, 3)] == [120, 240, 360]
    assert [_hours(blocks[SINGLE_GO]["time"], a) for a in (1, 2, 3)] == [72, 144, 216]
    assert [_hours(blocks[SINGLE_GO]["memory"], a) for a in (1, 2, 3)] == [40, 80, 120]


def test_single_sample_profile_has_no_joint_selector_values():
    # the joint selectors exist in every profile (they live in conf/modules.config), but they
    # must never change what the single-sample process resolves to
    single = _selector_blocks(_nextflow_config("test"))
    assert [_hours(single[SINGLE_PY]["time"], a) for a in (1, 2)] == [120, 240]
    assert single[JOINT_PY]["time"] != single[SINGLE_PY]["time"]


def test_unsupported_expression_raises():
    with pytest.raises(AssertionError, match="unsupported resource expression"):
        _hours("{ someFunction(task.attempt) }", 1)
