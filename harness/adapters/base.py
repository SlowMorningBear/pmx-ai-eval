"""Universal Agent Adapters for CLI, IDE, and Custom SDK integration."""

from __future__ import annotations

import importlib
import subprocess
from abc import ABC, abstractmethod
from pathlib import Path
from typing import Dict, Any


class AgentAdapter(ABC):
    """Base contract for running any AI Agent inside an isolated task workspace."""

    name: str = "base"

    @abstractmethod
    def run(self, workspace_dir: Path, prompt_path: Path, timeout_sec: int = 600) -> Dict[str, Any]:
        """Execute the agent against workspace_dir and return execution telemetry."""


class ClaudeCodeAdapter(AgentAdapter):
    """Headless CLI adapter for Anthropic Claude Code (`claude -p`)."""

    name = "claude-code"

    def run(self, workspace_dir: Path, prompt_path: Path, timeout_sec: int = 600) -> Dict[str, Any]:
        prompt_text = prompt_path.read_text(encoding="utf-8")
        cmd = ["claude", "-p", prompt_text, "--output-format", "json"]
        proc = subprocess.run(cmd, cwd=workspace_dir, capture_output=True, text=True, timeout=timeout_sec)
        return {"adapter": self.name, "returncode": proc.returncode, "stdout": proc.stdout[-2000:], "stderr": proc.stderr[-2000:]}


class KiloCodeAdapter(AgentAdapter):
    """Headless CLI adapter for Kilo Code (`kilocode --auto`)."""

    name = "kilocode"

    def run(self, workspace_dir: Path, prompt_path: Path, timeout_sec: int = 600) -> Dict[str, Any]:
        prompt_text = prompt_path.read_text(encoding="utf-8")
        cmd = ["kilocode", "--auto", prompt_text]
        proc = subprocess.run(cmd, cwd=workspace_dir, capture_output=True, text=True, timeout=timeout_sec)
        return {"adapter": self.name, "returncode": proc.returncode, "stdout": proc.stdout[-2000:], "stderr": proc.stderr[-2000:]}


class CopilotWorkspaceAdapter(AgentAdapter):
    """Human-in-the-loop IDE adapter for GitHub Copilot / Cursor / Kilo Code IDE."""

    name = "copilot-ide"

    def run(self, workspace_dir: Path, prompt_path: Path, timeout_sec: int = 600) -> Dict[str, Any]:
        return {
            "adapter": self.name,
            "returncode": 0,
            "message": (
                f"Workspace ready at {workspace_dir}. Open it in VS Code with GitHub Copilot / Kilo Code, "
                f"follow {prompt_path.name}, generate solution.json, then run `pmx-eval grade`."
            ),
        }


class CustomSDKAdapter(AgentAdapter):
    """Dynamic Python hook adapter (`module.path:run_agent`)."""

    name = "custom-sdk"

    def __init__(self, entrypoint: str) -> None:
        if ":" not in entrypoint:
            raise ValueError("Custom SDK entrypoint must use 'module.path:function_name' format.")
        mod_name, func_name = entrypoint.split(":", 1)
        mod = importlib.import_module(mod_name)
        self._fn = getattr(mod, func_name)

    def run(self, workspace_dir: Path, prompt_path: Path, timeout_sec: int = 600) -> Dict[str, Any]:
        result = self._fn(workspace_dir=workspace_dir, prompt_path=prompt_path)
        return {"adapter": self.name, "returncode": 0, "result": result}


def get_adapter(name: str, custom_entrypoint: str | None = None) -> AgentAdapter:
    registry = {
        "claude-code": ClaudeCodeAdapter,
        "kilocode": KiloCodeAdapter,
        "copilot-ide": CopilotWorkspaceAdapter,
    }
    if name == "custom-sdk":
        if not custom_entrypoint:
            raise ValueError("--entrypoint is required when --agent custom-sdk is selected.")
        return CustomSDKAdapter(custom_entrypoint)
    if name not in registry:
        raise ValueError(f"Unknown adapter '{name}'. Available: {list(registry.keys()) + ['custom-sdk']}")
    return registry[name]()
