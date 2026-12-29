#!/usr/bin/env python3
"""Verify that every container tag in conf/containers.config exists on Quay.io or Docker Hub."""

from __future__ import annotations

import argparse
import json
import re
import sys
import urllib.error
import urllib.request
from pathlib import Path

CONTAINER_RE = re.compile(r"container\s*=\s*['\"]([^'\"]+)['\"]")


def parse_containers(config_path: Path) -> list[str]:
    text = config_path.read_text(encoding="utf-8")
    seen: list[str] = []
    for match in CONTAINER_RE.finditer(text):
        img = match.group(1).strip()
        if img not in seen:
            seen.append(img)
    return seen


def http_get_json(url: str, timeout: int = 15) -> tuple[int, dict | None]:
    req = urllib.request.Request(url, headers={"User-Agent": "FungiPhyloGen-verifier/2.0"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return resp.status, json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as err:
        return err.code, None


def check_quay(repo: str, tag: str) -> tuple[bool, list[str]]:
    url = f"https://quay.io/api/v1/repository/{repo}/tag/?specificTag={tag}&onlyActiveTags=true"
    status, data = http_get_json(url)
    if status == 200 and data and data.get("tags"):
        return True, []
    prefix = tag.split("--", 1)[0]
    suggest_url = f"https://quay.io/api/v1/repository/{repo}/tag/?filter_tag_name=like:{prefix}&onlyActiveTags=true&limit=10"
    s_status, s_data = http_get_json(suggest_url)
    suggestions = [t["name"] for t in s_data.get("tags", [])] if (s_status == 200 and s_data) else []
    return False, suggestions


def check_dockerhub(repo: str, tag: str) -> tuple[bool, list[str]]:
    if "/" not in repo:
        repo = f"library/{repo}"
    url = f"https://hub.docker.com/v2/repositories/{repo}/tags/{tag}/"
    status, _ = http_get_json(url)
    if status == 200:
        return True, []
    prefix = tag.split("-", 1)[0]
    suggest_url = f"https://hub.docker.com/v2/repositories/{repo}/tags/?name={prefix}&page_size=10"
    s_status, s_data = http_get_json(suggest_url)
    suggestions = [t["name"] for t in s_data.get("results", [])] if (s_status == 200 and s_data) else []
    return False, suggestions


def verify_image(image: str) -> tuple[bool, list[str]]:
    if ":" not in image:
        return False, ["missing explicit version tag"]
    name, tag = image.rsplit(":", 1)
    if name.startswith("quay.io/"):
        return check_quay(name.removeprefix("quay.io/"), tag)
    if name.startswith("docker.io/"):
        return check_dockerhub(name.removeprefix("docker.io/"), tag)
    return check_dockerhub(name, tag)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--config",
        type=Path,
        default=Path("conf/containers.config"),
        help="Path to containers.config",
    )
    args = parser.parse_args()

    images = parse_containers(args.config)
    if not images:
        print(f"ERROR: No container definitions found in {args.config}", file=sys.stderr)
        return 2

    failures = 0
    for image in images:
        ok, suggestions = verify_image(image)
        if ok:
            print(f"[OK]   {image}")
        else:
            failures += 1
            print(f"[FAIL] {image}")
            if suggestions:
                print(f"       Available matching tags: {', '.join(suggestions[:8])}")

    print(f"\nChecked {len(images)} unique images: {len(images) - failures} OK, {failures} failed.")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
