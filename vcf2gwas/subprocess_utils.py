from __future__ import annotations

import shutil
import subprocess
import sys
from collections.abc import Sequence
from typing import Any


def check_external_tools(
    tools: Sequence[str] = ("bcftools", "plink", "plink2", "gemma"),
) -> dict[str, str | None]:
    """Return resolved executable paths (or None if missing) for external tools."""
    return {tool: shutil.which(tool) for tool in tools}


def _run_subprocess(
    cmd: Sequence[str],
    tool_name: str,
    log: Any = None,
    hint: str | None = None,
) -> subprocess.CompletedProcess[str]:
    """Run an external bioinformatics CLI tool and surface stderr/hints on failure."""
    process = subprocess.run(list(cmd), capture_output=True, text=True)
    if process.returncode != 0:
        stderr = (process.stderr or "").strip()
        stdout = (process.stdout or "").strip()
        detail = stderr or stdout or f"exit code {process.returncode}"
        msg = f"{tool_name} failed (exit code {process.returncode}): {detail}"
        if hint:
            msg = f"{msg}\nHint: {hint}"
        if log is not None:
            log.error_log(msg)
        print(msg, file=sys.stderr)
        process.check_returncode()
    return process
