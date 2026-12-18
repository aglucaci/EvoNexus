"""Terminal presentation: banner, colour, and the stdout/stderr split.

**Everything here writes to stderr.** The result of a command is JSON on
stdout and nothing else, so `sieve ... | jq` works and a banner can never
corrupt a payload. That split is the whole design: ornament and progress go
to the terminal, data goes down the pipe.

Colour is suppressed when stderr is not a TTY, when ``NO_COLOR`` is set (see
no-color.org), or when ``--no-color`` is passed, so redirected logs stay
readable.
"""

from __future__ import annotations

import json
import os
import platform
import shutil
import sys
from pathlib import Path
from typing import Any

# ANSI codes, applied only when _enabled() says so.
_CODES = {
    "reset": "\033[0m",
    "bold": "\033[1m",
    "dim": "\033[2m",
    "red": "\033[31m",
    "green": "\033[32m",
    "yellow": "\033[33m",
    "blue": "\033[34m",
    "magenta": "\033[35m",
    "cyan": "\033[36m",
    "grey": "\033[90m",
}

_STATE = {"color": None, "verbose": False, "quiet": False}

BANNER = r"""
   ___ _
  / __(_)_____   _____
  \__ \ |/ _ \ \ / / _ \
  ___) | |  __/\ V /  __/
 |____/_|\___| \_/ \___|
"""


def configure(color: bool | None = None, verbose: bool = False,
              quiet: bool = False) -> None:
    _STATE["color"] = color
    _STATE["verbose"] = verbose
    _STATE["quiet"] = quiet


def _enabled() -> bool:
    if _STATE["color"] is not None:
        return bool(_STATE["color"])
    if os.environ.get("NO_COLOR"):
        return False
    if os.environ.get("TERM") == "dumb":
        return False
    return sys.stderr.isatty()


def paint(text: str, *styles: str) -> str:
    if not _enabled() or not styles:
        return text
    prefix = "".join(_CODES.get(s, "") for s in styles)
    return f"{prefix}{text}{_CODES['reset']}" if prefix else text


def _emit(line: str) -> None:
    if not _STATE["quiet"]:
        print(line, file=sys.stderr, flush=True)


def version() -> str:
    try:
        import sieve

        return str(getattr(sieve, "__version__", "unknown"))
    except Exception:
        return "unknown"


def banner(command: str | None = None, inputs: dict[str, Any] | None = None) -> None:
    """The banner, the version, and what this invocation was pointed at."""
    if _STATE["quiet"]:
        return
    for line in BANNER.strip("\n").splitlines():
        _emit(paint(line, "cyan", "bold"))
    _emit(paint("  reproducible virome ecology and evolution", "dim"))
    _emit("")

    meta = {
        "version": version(),
        "python": platform.python_version(),
        "platform": f"{platform.system()} {platform.machine()}",
    }
    if command:
        meta = {"command": command, **meta}
    _kv_block(meta, key_style=("grey",), value_style=("bold",))

    if inputs:
        _emit("")
        _emit(paint("  input", "yellow", "bold"))
        _kv_block(inputs, key_style=("grey",), value_style=())
    _emit("")
    _emit(paint("  " + "-" * min(66, max(20, (shutil.get_terminal_size((80, 24)).columns - 4))), "grey"))


def _kv_block(items: dict[str, Any], key_style: tuple[str, ...],
              value_style: tuple[str, ...]) -> None:
    if not items:
        return
    width = max(len(str(k)) for k in items)
    for key, value in items.items():
        rendered = _render_value(value)
        _emit(f"  {paint(str(key).rjust(width), *key_style)}  "
              f"{paint(rendered, *value_style)}")


def _render_value(value: Any) -> str:
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, (list, tuple)):
        return ", ".join(str(v) for v in value) or "-"
    if value is None:
        return "-"
    return str(value)


def describe_inputs(args: Any) -> dict[str, Any]:
    """What this invocation was pointed at, for the banner.

    Reports only arguments that name something on disk or identify the work,
    and marks a path that does not exist — a missing input is the commonest
    reason a run does nothing useful, and it is cheaper to see it here than
    to read it out of a traceback.
    """
    interesting = ("dataset", "frame", "processed_dir", "deposit_dir", "results_dir",
                   "out", "out_dir", "posterior_dir", "only", "models", "resolution",
                   "engine", "draws", "tune", "chains", "cores", "seed")
    inputs: dict[str, Any] = {}
    for name in interesting:
        if not hasattr(args, name):
            continue
        value = getattr(args, name)
        if value is None or value == [] or value is False:
            continue
        # Only inputs are checked for existence: an output directory that does
        # not exist yet is the normal case, and flagging it would be noise.
        if name in {"out", "out_dir"}:
            inputs[name] = str(value)
        elif name.endswith(("dir", "frame")):
            path = Path(str(value))
            inputs[name] = str(value) if path.exists() else f"{value}  (missing)"
        else:
            inputs[name] = value
    return inputs


# -- progress -------------------------------------------------------------
def step(message: str) -> None:
    _emit(f"  {paint('>', 'blue', 'bold')} {message}")


def detail(message: str) -> None:
    """Shown only with --verbose."""
    if _STATE["verbose"]:
        _emit(f"    {paint(message, 'grey')}")


def ok(message: str) -> None:
    _emit(f"  {paint('OK', 'green', 'bold')}   {message}")


def warn(message: str) -> None:
    _emit(f"  {paint('WARN', 'yellow', 'bold')} {message}")


def gate_fail(message: str) -> None:
    """A gate's finding about the data, not a failure of the software."""
    _emit(f"  {paint('GATE', 'magenta', 'bold')} {paint(message, 'magenta')}")


def error(message: str) -> None:
    _emit(f"  {paint('ERROR', 'red', 'bold')} {paint(message, 'red')}")


def result(payload: Any) -> None:
    """The command's result: JSON, on stdout, alone."""
    print(json.dumps(payload, indent=2, default=str), flush=True)
