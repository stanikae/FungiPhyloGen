#!/usr/bin/env python3
"""Policy tests for Conda YAML channel ordering and pinned container coverage."""

from __future__ import annotations

import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LIB_DIR = ROOT / "lib"
MODULES_DIR = ROOT / "modules"
CONTAINERS_CONFIG = ROOT / "conf" / "containers.config"

PROCESS_NAME_RE = re.compile(r"^\s*process\s+([A-Za-z0-9_]+)\s*\{", re.MULTILINE)
INCLUDE_ALIAS_RE = re.compile(r"include\s*\{\s*([A-Za-z0-9_]+)\s+as\s+([A-Za-z0-9_]+)\s*\}")
WITH_NAME_RE = re.compile(r"withName:\s*['\"]([^'\"]+)['\"]")
CONTAINER_RE = re.compile(r"container\s*=\s*['\"]([^'\"]+)['\"]")


def parse_channels(yml_path: Path) -> list[str]:
    channels: list[str] = []
    in_channels = False
    for raw in yml_path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if line == "channels:":
            in_channels = True
            continue
        if in_channels:
            if line.startswith("- "):
                channels.append(line[2:].strip())
            else:
                break
    return channels


class CondaAndContainerPolicyTests(unittest.TestCase):
    def test_conda_yml_channel_priority_and_no_defaults(self):
        yml_files = sorted(LIB_DIR.glob("*.yml"))
        self.assertGreaterEqual(len(yml_files), 7)
        for yml in yml_files:
            channels = parse_channels(yml)
            self.assertGreaterEqual(len(channels), 1, f"{yml.name} has no channels")
            self.assertNotIn("defaults", channels, f"{yml.name} must not use 'defaults'")
            self.assertNotIn("anaconda", channels, f"{yml.name} must not use 'anaconda'")
            self.assertEqual(
                channels[0],
                "conda-forge",
                f"{yml.name} must list 'conda-forge' first (found {channels})",
            )
            if "bioconda" in channels:
                self.assertEqual(
                    channels.index("bioconda"),
                    1,
                    f"{yml.name} must list 'bioconda' immediately after 'conda-forge'",
                )

    def test_all_containers_are_explicitly_pinned(self):
        text = CONTAINERS_CONFIG.read_text(encoding="utf-8")
        images = CONTAINER_RE.findall(text)
        self.assertGreaterEqual(len(images), 14)
        for image in images:
            self.assertIn(":", image, f"Container image lacks version tag: {image}")
            tag = image.rsplit(":", 1)[1]
            self.assertNotEqual(tag.lower(), "latest", f"Floating :latest tag forbidden: {image}")
            self.assertTrue(tag, f"Empty tag in container image: {image}")

    def test_every_workflow_process_has_container_selector(self):
        cfg_text = CONTAINERS_CONFIG.read_text(encoding="utf-8")
        patterns = [re.compile(p) for p in WITH_NAME_RE.findall(cfg_text)]

        # Map aliased process names (e.g., fqc -> FASTQCRAW, FASTQCCLEAN)
        wf_text = (ROOT / "workflows" / "fpg.nf").read_text(encoding="utf-8")
        aliases: dict[str, list[str]] = {}
        for orig, alias in INCLUDE_ALIAS_RE.findall(wf_text):
            aliases.setdefault(orig, []).append(alias)

        for mod_file in sorted(MODULES_DIR.glob("*.nf")):
            for proc in PROCESS_NAME_RE.findall(mod_file.read_text(encoding="utf-8")):
                names_to_check = aliases.get(proc, [proc])
                for name in names_to_check:
                    fq = f"FUNGIPHYLOGEN:{name}"
                    matched = any(pat.search(fq) for pat in patterns)
                    self.assertTrue(
                        matched,
                        f"Process '{name}' (from {mod_file.name}) has no matching container in conf/containers.config",
                    )


if __name__ == "__main__":
    unittest.main(verbosity=2)
