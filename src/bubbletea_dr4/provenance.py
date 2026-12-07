"""Lock-safe SHA-256 provenance logging for files written under the external storage root."""

from __future__ import annotations

import csv
import fcntl
import hashlib
import json
import os
import subprocess
import sys
from datetime import UTC, datetime
from pathlib import Path

from bubbletea_dr4.config import MANIFESTS_STORAGE_DIR, PROJECT_ROOT, STORAGE_DIR

PROVENANCE_FIELDS = [
    "output",
    "sha256",
    "size_bytes",
    "script",
    "arguments",
    "commit",
    "uncommitted_changes",
    "inputs",
    "recorded_at",
]
HASH_CHUNK_BYTES = 4 * 1024 * 1024


def now_utc_iso() -> str:
    """Return current UTC timestamp in ISO-8601 format."""
    return datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_file(path: Path) -> str:
    """Compute the streaming SHA-256 hex digest of a file."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        while chunk := stream.read(HASH_CHUNK_BYTES):
            digest.update(chunk)
    return digest.hexdigest()


def git_state() -> tuple[str, bool]:
    """Return the current HEAD commit hash and whether tracked files have uncommitted edits."""

    def run_git(*arguments: str) -> str:
        completed = subprocess.run(
            ["git", *arguments],
            cwd=PROJECT_ROOT,
            capture_output=True,
            text=True,
            stdin=subprocess.DEVNULL,
            check=False,
        )
        return completed.stdout.strip()

    return run_git("rev-parse", "HEAD"), bool(
        run_git("status", "--porcelain", "--untracked-files=no")
    )


def relative_to_known_root(path: Path) -> str:
    """Express ``path`` relative to ``STORAGE_DIR`` or ``PROJECT_ROOT`` when possible."""
    resolved = Path(path).resolve()
    for root in (STORAGE_DIR.resolve(), PROJECT_ROOT.resolve()):
        if resolved.is_relative_to(root):
            return resolved.relative_to(root).as_posix()
    return resolved.as_posix()


def record_outputs(
    outputs: list[Path],
    inputs: list[Path | str],
    log_path: Path | None = None,
) -> Path:
    """Append verified SHA-256 provenance rows using an exclusive file lock."""
    commit, uncommitted = git_state()
    script_label = relative_to_known_root(Path(sys.argv[0]))
    serialized_inputs = [
        relative_to_known_root(item) if isinstance(item, Path) else str(item) for item in inputs
    ]
    target_log = log_path or (MANIFESTS_STORAGE_DIR / "provenance.csv")
    target_log.parent.mkdir(parents=True, exist_ok=True)
    with target_log.open("a", newline="", encoding="utf-8") as stream:
        fcntl.flock(stream.fileno(), fcntl.LOCK_EX)
        writer = csv.DictWriter(stream, fieldnames=PROVENANCE_FIELDS)
        if stream.seek(0, os.SEEK_END) == 0:
            writer.writeheader()
        for output in outputs:
            output_path = Path(output)
            writer.writerow(
                {
                    "output": relative_to_known_root(output_path),
                    "sha256": sha256_file(output_path),
                    "size_bytes": output_path.stat().st_size,
                    "script": script_label,
                    "arguments": json.dumps(sys.argv[1:]),
                    "commit": commit,
                    "uncommitted_changes": uncommitted,
                    "inputs": json.dumps(serialized_inputs),
                    "recorded_at": now_utc_iso(),
                }
            )
        stream.flush()
        os.fsync(stream.fileno())
    return target_log
