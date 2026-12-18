#!/usr/bin/env python3
"""Cache gofasta results keyed by semantic arguments and input content hashes."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping, Sequence

SCHEMA = 1
REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_CACHE_DIR = REPO_ROOT / "test" / "cache" / "gofasta"


class GofastaCacheError(RuntimeError):
    """Raised when a cache miss cannot be populated or a cache entry is unusable."""


@dataclass(frozen=True)
class CachedResult:
    stdout: str
    stderr: str
    returncode: int
    cache_hit: bool
    cache_path: Path
    gofasta_version: str


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _validate_part(value: str, label: str) -> Path:
    path = Path(value)
    if not value or path.is_absolute() or ".." in path.parts:
        raise GofastaCacheError(f"error: invalid gofasta cache {label}: {value!r}")
    return path


def cache_directory(cache_dir: Path | str | None = None,
                    env: Mapping[str, str] | None = None) -> Path:
    if cache_dir is not None:
        return Path(cache_dir)
    env = os.environ if env is None else env
    override = env.get("GOFASTA_CACHE_DIR")
    return Path(override) if override else DEFAULT_CACHE_DIR


def cache_path(scope: str, cache_id: str,
               cache_dir: Path | str | None = None,
               env: Mapping[str, str] | None = None) -> Path:
    root = cache_directory(cache_dir, env)
    scope_path = _validate_part(scope, "scope")
    id_path = _validate_part(cache_id, "id")
    if len(id_path.parts) != 1:
        raise GofastaCacheError(f"error: invalid gofasta cache id: {cache_id!r}")
    return root / scope_path / f"{cache_id}.json"


def resolve_gofasta(explicit: str | None = None,
                    env: Mapping[str, str] | None = None) -> str | None:
    env = os.environ if env is None else env
    candidate = explicit or env.get("GOFASTA") or "gofasta"
    candidate = str(candidate).strip()
    if not candidate:
        return None
    found = shutil.which(candidate)
    if found:
        return found
    path = Path(candidate)
    if path.is_file() and os.access(path, os.X_OK):
        return str(path)
    return None


def _gofasta_version(executable: str) -> str:
    try:
        proc = subprocess.run(
            [executable, "--version"],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            check=False,
        )
    except OSError:
        return "unknown"
    text = (proc.stdout or "").strip()
    if proc.returncode == 0 and text:
        return text.splitlines()[-1].strip()
    return "unknown"


def _normalized_args(args: Sequence[str], input_files: Mapping[str, Path | str]) -> list[str]:
    path_names: dict[str, str] = {}
    for name, path_value in input_files.items():
        path = Path(path_value)
        path_names[str(path)] = f"<{name}>"
        path_names[str(path.resolve())] = f"<{name}>"
    return [path_names.get(arg, arg) for arg in args]


def _cache_key(scope: str, cache_id: str, normalized_args: Sequence[str],
               input_hashes: Mapping[str, str],
               key_values: Mapping[str, Any]) -> str:
    payload = {
        "schema": SCHEMA,
        "tool": "gofasta",
        "scope": scope,
        "id": cache_id,
        "args": list(normalized_args),
        "key_values": key_values,
        "input_hashes": dict(input_hashes),
    }
    encoded = json.dumps(
        payload, sort_keys=True, separators=(",", ":"), ensure_ascii=False
    ).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def _read_cache(path: Path, expected_key: str) -> tuple[CachedResult | None, str | None]:
    if not path.exists():
        return None, None
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        if not isinstance(data, dict):
            return None, f"cache entry is not a JSON object: {path}"
        if data.get("schema") != SCHEMA:
            return None, f"unsupported cache schema in {path}"
        if data.get("key") != expected_key:
            return None, None
        stdout = data.get("stdout")
        stderr = data.get("stderr", "")
        returncode = data.get("returncode", 0)
        if not isinstance(stdout, str) or not isinstance(stderr, str) or not isinstance(returncode, int):
            return None, f"malformed cache entry: {path}"
        return (
            CachedResult(
                stdout=stdout,
                stderr=stderr,
                returncode=returncode,
                cache_hit=True,
                cache_path=path,
                gofasta_version=str(data.get("gofasta_version", "unknown")),
            ),
            None,
        )
    except (OSError, json.JSONDecodeError, ValueError) as exc:
        return None, f"invalid cache entry {path}: {exc}"


def _write_cache(path: Path, entry: Mapping[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temp_name = tempfile.mkstemp(
        prefix=f".{path.name}.tmp.", dir=str(path.parent), text=True
    )
    temp_path = Path(temp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            json.dump(entry, handle, indent=2, ensure_ascii=False)
            handle.write("\n")
        os.replace(temp_path, path)
    except Exception:
        try:
            temp_path.unlink()
        except FileNotFoundError:
            pass
        raise


def run_gofasta_cached(
    scope: str,
    cache_id: str,
    args: Sequence[str],
    input_files: Mapping[str, Path | str],
    key_values: Mapping[str, Any] | None = None,
    *,
    cache_dir: Path | str | None = None,
    gofasta: str | None = None,
    refresh: bool | None = None,
    env: Mapping[str, str] | None = None,
) -> CachedResult:
    """Return cached gofasta output, invoking gofasta only on a cache miss."""
    env_map = os.environ if env is None else env
    resolved_cache_dir = cache_directory(cache_dir, env_map)
    path = cache_path(scope, cache_id, resolved_cache_dir, env_map)
    semantic = dict(key_values or {})
    input_hashes = {name: sha256_file(Path(p)) for name, p in input_files.items()}
    normalized_args = _normalized_args(args, input_files)
    key = _cache_key(scope, cache_id, normalized_args, input_hashes, semantic)
    refresh_requested = (
        refresh if refresh is not None
        else env_map.get("GOFASTA_CACHE_REFRESH", "").lower() in {"1", "true", "yes"}
    )

    cache_problem = None
    if not refresh_requested:
        cached, cache_problem = _read_cache(path, key)
        if cached is not None:
            return cached

    executable = resolve_gofasta(gofasta, env_map)
    if executable is None:
        detail = f" ({cache_problem})" if cache_problem else ""
        raise GofastaCacheError(
            f"error: gofasta cache miss for {scope}/{cache_id} at {path}{detail}; "
            "install gofasta or set GOFASTA=/path/to/gofasta to populate it"
        )

    proc = subprocess.run(
        [executable, *args],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise GofastaCacheError(
            f"error: gofasta failed for {scope}/{cache_id} "
            f"(exit {proc.returncode}): {proc.stderr[:500]}"
        )

    version = _gofasta_version(executable)
    entry = {
        "schema": SCHEMA,
        "scope": scope,
        "id": cache_id,
        "key": key,
        "gofasta_version": version,
        "args": normalized_args,
        "key_values": semantic,
        "input_hashes": input_hashes,
        "returncode": proc.returncode,
        "stdout": proc.stdout,
        "stderr": proc.stderr,
    }
    _write_cache(path, entry)
    return CachedResult(
        stdout=proc.stdout,
        stderr=proc.stderr,
        returncode=proc.returncode,
        cache_hit=False,
        cache_path=path,
        gofasta_version=version,
    )


def _parse_pairs(values: Sequence[str], label: str) -> dict[str, str]:
    result: dict[str, str] = {}
    for value in values:
        if "=" not in value:
            raise GofastaCacheError(f"error: --{label} must be NAME=VALUE: {value!r}")
        key, item = value.split("=", 1)
        if not key:
            raise GofastaCacheError(f"error: empty name in --{label}: {value!r}")
        result[key] = item
    return result


def _split_command(argv: Sequence[str]) -> tuple[list[str], list[str]]:
    if "--" in argv:
        index = list(argv).index("--")
        return list(argv[:index]), list(argv[index + 1:])
    return list(argv), []


def main(argv: Sequence[str] | None = None) -> int:
    raw = list(sys.argv[1:] if argv is None else argv)
    own, command_args = _split_command(raw)
    if own and own[0] == "run":
        own = own[1:]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scope", required=True)
    parser.add_argument("--id", required=True)
    parser.add_argument("--input", action="append", default=[], metavar="NAME=PATH")
    parser.add_argument("--key", action="append", default=[], metavar="NAME=VALUE")
    parser.add_argument("--stdout-file", default=None)
    parser.add_argument("--stderr-file", default=None)
    parser.add_argument("--gofasta", default=None)
    parser.add_argument("--cache-dir", default=None)
    parser.add_argument("--refresh", action="store_true")
    opts = parser.parse_args(own)

    if not command_args:
        parser.error("gofasta arguments are required after --")

    try:
        inputs = {name: Path(path) for name, path in _parse_pairs(opts.input, "input").items()}
        key_values = _parse_pairs(opts.key, "key")
        result = run_gofasta_cached(
            opts.scope,
            opts.id,
            command_args,
            inputs,
            key_values,
            cache_dir=opts.cache_dir,
            gofasta=opts.gofasta or None,
            refresh=opts.refresh or None,
        )
    except GofastaCacheError as exc:
        print(str(exc), file=sys.stderr)
        return 1

    if opts.stdout_file:
        Path(opts.stdout_file).write_text(result.stdout, encoding="utf-8")
    else:
        sys.stdout.write(result.stdout)
    if opts.stderr_file:
        Path(opts.stderr_file).write_text(result.stderr, encoding="utf-8")
    else:
        sys.stderr.write(result.stderr)
    return result.returncode


if __name__ == "__main__":
    raise SystemExit(main())
