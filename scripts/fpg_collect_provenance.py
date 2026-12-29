#!/usr/bin/env python3
"""Aggregate per-process tool versions into software_versions.yml,
tool_versions_manifest.tsv, and run_provenance.json.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path

SCHEMA_VERSION = "1.0"


class ProvenanceError(RuntimeError):
    """Raised when version YAML inputs are malformed or conflicting."""


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def strip_quotes(value: str) -> str:
    text = value.strip()
    if len(text) >= 2 and text[0] == text[-1] and text[0] in {"'", '"'}:
        return text[1:-1]
    return text


def parse_version_file(path: Path) -> dict[str, dict[str, str]]:
    parsed: dict[str, dict[str, str]] = {}
    current_process: str | None = None
    for line_num, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
        stripped = raw.strip()
        if not stripped or stripped.startswith("#"):
            continue
        if not raw.startswith((" ", "\t")):
            if not stripped.endswith(":"):
                raise ProvenanceError(
                    f"{path}:{line_num}: expected process heading ending with ':'"
                )
            current_process = strip_quotes(stripped[:-1])
            if not current_process:
                raise ProvenanceError(f"{path}:{line_num}: empty process name")
            parsed.setdefault(current_process, {})
        else:
            if current_process is None:
                raise ProvenanceError(
                    f"{path}:{line_num}: indented tool entry without process heading"
                )
            if ":" not in stripped:
                raise ProvenanceError(
                    f"{path}:{line_num}: expected 'key: value' entry"
                )
            key, val = stripped.split(":", 1)
            tool = strip_quotes(key)
            version = strip_quotes(val)
            if not tool:
                raise ProvenanceError(f"{path}:{line_num}: empty tool key")
            parsed[current_process][tool] = version
    return parsed


def split_runtime(runtime_value: str | None) -> tuple[str, str]:
    if not runtime_value:
        return "unknown", "unknown"
    if ":" in runtime_value:
        backend, detail = runtime_value.split(":", 1)
        return backend.strip() or "unknown", detail.strip() or "unknown"
    return runtime_value.strip(), "unknown"


def merge_version_files(paths: list[Path]) -> dict[str, dict]:
    merged: dict[str, dict] = {}
    for path in sorted(paths):
        entries = parse_version_file(path)
        for process_name, kv in entries.items():
            runtime_raw = kv.get("_runtime")
            backend, env_or_image = split_runtime(runtime_raw)
            record = merged.setdefault(
                process_name,
                {
                    "backend": backend,
                    "environment_or_image": env_or_image,
                    "tools": {},
                },
            )
            if record["backend"] == "unknown" and backend != "unknown":
                record["backend"] = backend
                record["environment_or_image"] = env_or_image
            for tool, version in kv.items():
                if tool == "_runtime":
                    continue
                existing = record["tools"].get(tool)
                if existing is not None and existing != version:
                    raise ProvenanceError(
                        f"Conflicting versions for {process_name} / {tool}: "
                        f"{existing!r} vs {version!r}"
                    )
                record["tools"][tool] = version
    if not merged:
        raise ProvenanceError("No process tool versions were found in the input files.")
    return merged


def write_software_versions_yml(path: Path, merged: dict[str, dict]) -> None:
    lines: list[str] = []
    for process_name in sorted(merged):
        tools = merged[process_name]["tools"]
        if not tools:
            continue
        lines.append(f'"{process_name}":')
        for tool in sorted(tools):
            version = tools[tool].replace('"', '\\"')
            lines.append(f'    {tool}: "{version}"')
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_manifest_tsv(path: Path, merged: dict[str, dict]) -> None:
    fields = ["process", "tool", "version", "backend", "environment_or_image"]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for process_name in sorted(merged):
            rec = merged[process_name]
            for tool in sorted(rec["tools"]):
                writer.writerow(
                    {
                        "process": process_name,
                        "tool": tool,
                        "version": rec["tools"][tool],
                        "backend": rec["backend"],
                        "environment_or_image": rec["environment_or_image"],
                    }
                )


def file_metadata(path: Path | None) -> dict | None:
    if path is None:
        return None
    if not path.is_file():
        raise ProvenanceError(f"Referenced input file does not exist: {path}")
    return {
        "filename": path.name,
        "size_bytes": path.stat().st_size,
        "sha256": sha256_file(path),
    }


def read_pipeline_version(path: Path | None) -> str:
    if path is None:
        return "unknown"
    if not path.is_file():
        raise ProvenanceError(f"Pipeline version file not found: {path}")
    version = path.read_text(encoding="utf-8").strip()
    if not version:
        raise ProvenanceError(f"Pipeline version file is empty: {path}")
    return version


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--version-files", nargs="+", type=Path, required=True,
        help="Per-process versions.yml files to aggregate.",
    )
    parser.add_argument("--output-dir", type=Path, default=Path("."))
    parser.add_argument("--pipeline-version-file", type=Path)
    parser.add_argument("--git-commit", default="unknown")
    parser.add_argument("--nextflow-version", default="unknown")
    parser.add_argument("--execution-profile", default="unknown")
    parser.add_argument("--container-engine", default="none")
    parser.add_argument("--project-name", default="unknown")
    parser.add_argument("--filter-profile", default="unknown")
    parser.add_argument("--effective-filter", default="unknown")
    parser.add_argument("--ploidy", type=int, default=1)
    parser.add_argument("--refseq", type=Path)
    parser.add_argument("--gbk", type=Path)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    merged = merge_version_files(args.version_files)
    pipeline_version = read_pipeline_version(args.pipeline_version_file)

    yml_path = args.output_dir / "software_versions.yml"
    tsv_path = args.output_dir / "tool_versions_manifest.tsv"
    json_path = args.output_dir / "run_provenance.json"

    write_software_versions_yml(yml_path, merged)
    write_manifest_tsv(tsv_path, merged)

    provenance = {
        "schema_version": SCHEMA_VERSION,
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "fungiphylogen": {
            "version": pipeline_version,
            "git_commit": args.git_commit,
        },
        "nextflow": {
            "version": args.nextflow_version,
            "profile": args.execution_profile,
            "container_engine": args.container_engine,
        },
        "collector_runtime": {
            "python": platform.python_version(),
            "platform": platform.platform(),
        },
        "run_configuration": {
            "project_name": args.project_name,
            "filter_profile": args.filter_profile,
            "effective_filter": args.effective_filter,
            "ploidy": args.ploidy,
            "merge_semantics": (
                "bcftools merge -0 (sparse per-sample records absent from a "
                "sample BCF are encoded as REF; see docs/SPEC.md)"
            ),
        },
        "references": {
            "refseq": file_metadata(args.refseq),
            "gbk": file_metadata(args.gbk),
        },
        "processes": {k: merged[k] for k in sorted(merged)},
    }
    json_path.write_text(
        json.dumps(provenance, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except ProvenanceError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise SystemExit(2)
