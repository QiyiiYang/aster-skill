#!/usr/bin/env python3
"""Render an ASTER shell template from a JSON parameter object."""

from __future__ import annotations

import argparse
import json
from pathlib import Path, PurePosixPath
import re
import shlex
import sys
from typing import Any

from runtime_binding import RuntimeBindingError, bind_config, bind_shell, load_runtime


PLACEHOLDER = re.compile(r"\{\{([A-Z][A-Z0-9_]*)\}\}")
SAFE_UNQUOTED = re.compile(r"^[A-Za-z0-9_./:@%+=,-]+$")
ROOT_DEFAULT = re.compile(r'(?m)^(    # ASTER_SKILL_ROOT_DEFAULT\n)    ASTER_SKILL_ROOT=.*$')


class RenderError(ValueError):
    pass


def placeholders(text: str) -> list[str]:
    return sorted(set(PLACEHOLDER.findall(text)))


def _scalar(value: Any) -> str:
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, (str, int, float)):
        result = str(value)
        if "\x00" in result or "\n" in result or "\r" in result or "{{" in result:
            raise RenderError("parameter values cannot contain NUL, newlines, or '{{'")
        return result
    raise RenderError(f"expected a scalar value, received {type(value).__name__}")


def render_text(text: str, config: dict[str, Any]) -> str:
    required = set(placeholders(text))
    supplied = set(config)
    missing = sorted(required - supplied)
    unknown = sorted(supplied - required)
    if missing:
        raise RenderError(f"missing parameters: {', '.join(missing)}")
    if unknown:
        raise RenderError(f"unknown parameters: {', '.join(unknown)}")

    def replace(match: re.Match[str]) -> str:
        key = match.group(1)
        value = config[key]
        if isinstance(value, list):
            if not value:
                raise RenderError(f"{key} cannot be an empty list")
            return " ".join(shlex.quote(_scalar(item)) for item in value)

        rendered = _scalar(value)
        start, end = match.span()
        quoted = start > 0 and end < len(text) and text[start - 1] == '"' and text[end] == '"'
        if quoted:
            return rendered.replace("\\", "\\\\").replace('"', '\\"').replace("$", "\\$").replace("`", "\\`")
        if not SAFE_UNQUOTED.fullmatch(rendered):
            raise RenderError(
                f"{key} is used outside quotes and contains unsafe characters: {rendered!r}"
            )
        return rendered

    rendered = PLACEHOLDER.sub(replace, text)
    unresolved = placeholders(rendered)
    if unresolved:
        raise RenderError(f"unresolved parameters: {', '.join(unresolved)}")
    return rendered


def load_config(path: Path) -> dict[str, Any]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise RenderError(f"cannot read JSON config {path}: {exc}") from exc
    if not isinstance(value, dict) or not all(isinstance(key, str) for key in value):
        raise RenderError("config must be a JSON object with string keys")
    return value


def bind_runtime_root(text: str, template: Path, skill_root: str | None = None) -> str:
    """Bind resource lookup to the execution host, independent of the job location."""
    if not ROOT_DEFAULT.search(text):
        if skill_root is not None:
            raise RenderError('--skill-root is only applicable to templates with an ASTER runtime root')
        return text
    if skill_root is None:
        candidates = (template.resolve().parent, *template.resolve().parents)
        root = next((p for p in candidates if (p/'SKILL.md').is_file()
                     and (p/'pipeline-templates/env/conda_init.sh').is_file()), None)
        if root is None:
            raise RenderError('cannot locate the Skill installation; provide --skill-root for the execution host')
        skill_root = str(root)
    skill_root = _scalar(skill_root)
    if not PurePosixPath(skill_root).is_absolute() or '\\' in skill_root:
        raise RenderError('--skill-root must be an absolute POSIX path on the execution host; render in Linux/WSL or specify the server path')
    return ROOT_DEFAULT.sub(lambda m:m[1]+'    ASTER_SKILL_ROOT='+shlex.quote(skill_root), text)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("template", type=Path)
    parser.add_argument("--list", action="store_true", help="list required placeholders")
    parser.add_argument("--config", type=Path, help="JSON parameter object")
    parser.add_argument("--output", type=Path, help="new rendered script path")
    parser.add_argument("--skill-root", help="absolute Skill installation path on the execution host (default: discovered installation)")
    parser.add_argument("--runtime-file", type=Path, help="execution-host tool paths and explicit direct/conda/mamba/micromamba runner")
    parser.add_argument("--task", action="append", help="confirmed task ID, repeat for additional components")
    args = parser.parse_args()

    try:
        text = args.template.read_text(encoding="utf-8")
        if args.list:
            if args.config or args.output or args.skill_root or args.runtime_file or args.task:
                raise RenderError("--list cannot be combined with rendering options")
            for key in placeholders(text):
                print(key)
            return 0
        if args.config is None or args.output is None:
            raise RenderError("rendering requires --config and --output")
        if args.template.resolve() == args.output.resolve():
            raise RenderError("refusing to overwrite the source template")
        if args.output.exists():
            raise RenderError(f"output already exists: {args.output}")
        config=load_config(args.config)
        if args.task and not args.runtime_file:
            raise RenderError('--task requires --runtime-file')
        runtime=load_runtime(args.runtime_file, args.task) if args.runtime_file else None
        if runtime and 'tasks' in runtime:
            modules = {t.split(':')[0] for t in runtime['tasks']}
            for directory in args.template.parents:
                if re.match(r'^L[1-5]-\d\d-', directory.name):
                    if directory.name[:5] not in modules:
                        raise RenderError('Runtime task scope does not include the template module')
                    break
        if runtime:
            config=bind_config(set(placeholders(text)),config,runtime)
        rendered = bind_runtime_root(render_text(text, config),args.template,args.skill_root)
        if runtime:
            rendered=bind_shell(rendered,runtime)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(rendered, encoding="utf-8", newline="\n")
    except (OSError, RenderError, RuntimeBindingError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    print(f"Rendered {args.template} -> {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
