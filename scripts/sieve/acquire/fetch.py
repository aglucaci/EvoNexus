"""Retrieve the registered deposits into a durable directory, and pin them.

The registry already records, for every candidate worth retrieving, the URLs
its artifacts live at. Until now those URLs were only ever followed by hand,
into a scratch directory that gets cleared. That is a reproducibility hole
with a familiar shape: the real-deposit tests resolve their paths through
environment variables and *skip silently* when the directory is empty, so a
cleared scratchpad does not fail the suite — it quietly stops checking.

This module closes it. ``fetch_registry`` walks the registry, downloads each
artifact into ``<out_dir>/<candidate_id>/<name>``, and checksums it.

**A pinned checksum is a promise, and a mismatch is a refusal.** Once a
deposit's SHA-256 is recorded in the lockfile, a download that does not match
it is never written to disk. The publisher may have corrected the file, or
the CDN may have served something else; either way the honest outcome is to
stop and say so, not to overwrite a file the analysis was validated against.
Re-pinning is a deliberate act (``--repin``), not a side effect of fetching.

**The lockfile is separate from the registry on purpose.** The registry is a
hand-curated YAML file full of folded scalars, comments and a deliberate key
order, written for people to read. Round-tripping it through a YAML dumper to
add two machine-generated fields would silently reformat all of it. So the
checksums go to ``config/deposits.lock.json`` instead — machine-written, and
visibly so.

The ``approx_bytes`` the registry already carries is used as a weak check for
artifacts that are not yet pinned: a file that arrives at a wildly different
size than the one someone measured is reported, even though nothing can be
proven about it. A weak signal named as weak beats no signal.

Downloaded files are untrusted data. They are written under ``out_dir``,
which holds no code, and every consumer is handed a path as an argument.
Nothing here imports from, or executes anything in, the download directory.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml

from sieve.acquire.sources import AcquisitionError, HttpClient
from sieve.core.io import sha256_file

DEFAULT_REGISTRY = "config/screening_candidates.yaml"
DEFAULT_LOCKFILE = "config/deposits.lock.json"
DEFAULT_OUT_DIR = "data/external"

#: How far an unpinned file's size may drift from the registry's
#: ``approx_bytes`` before the fetch reports it. Deposits get re-exported with
#: trivially different compression, so a few percent means nothing; a factor
#: of two means the publisher changed something.
SIZE_TOLERANCE = 0.25

#: Outcomes, worst first. The run's overall status is its worst artifact.
OUTCOMES = (
    "mismatch",      # pinned checksum did not match what the server sent
    "failed",        # could not be retrieved
    "missing",       # --check only: pinned, but not on disk
    "unpinned",      # retrieved, but no checksum was on record to verify it
    "fetched",       # retrieved and matched its pin
    "verified",      # already on disk, checksum matches the pin
    "cached",        # already on disk, nothing on record to verify it against
)

_FAILING = {"mismatch", "failed", "missing"}
_UNVERIFIED = {"unpinned", "cached"}


#: Reads one member of an archive to stdout. The archiver never writes a
#: file, so a crafted member path cannot escape the download directory: the
#: only path written is one this module builds from the registry's ``as``.
EXTRACT_COMMAND = ("bsdtar", "-xOf")


class FetchError(RuntimeError):
    """Raised when the fetch cannot proceed at all."""


@dataclass
class ArtifactResult:
    """What happened to one artifact."""

    candidate: str
    name: str
    url: str
    path: str
    outcome: str
    bytes: int | None = None
    sha256: str | None = None
    expected_sha256: str | None = None
    detail: str | None = None

    def to_dict(self) -> dict[str, Any]:
        return {
            "candidate": self.candidate,
            "name": self.name,
            "url": self.url,
            "path": self.path,
            "outcome": self.outcome,
            "bytes": self.bytes,
            "sha256": self.sha256,
            "expected_sha256": self.expected_sha256,
            "detail": self.detail,
        }


@dataclass
class FetchReport:
    """The whole run."""

    results: list[ArtifactResult] = field(default_factory=list)
    out_dir: str = ""
    lockfile: str = ""
    repinned: list[str] = field(default_factory=list)

    @property
    def counts(self) -> dict[str, int]:
        out: dict[str, int] = {}
        for item in self.results:
            out[item.outcome] = out.get(item.outcome, 0) + 1
        return out

    @property
    def total_bytes(self) -> int:
        return sum(r.bytes or 0 for r in self.results)

    @property
    def status(self) -> str:
        """``ok``, ``unverified`` or ``failed`` — the worst outcome present."""
        seen = {r.outcome for r in self.results}
        if seen & _FAILING:
            return "failed"
        if seen & _UNVERIFIED:
            return "unverified"
        return "ok"

    def failures(self) -> list[ArtifactResult]:
        return [r for r in self.results if r.outcome in _FAILING]

    def to_dict(self) -> dict[str, Any]:
        return {
            "out_dir": self.out_dir,
            "lockfile": self.lockfile,
            "status": self.status,
            "counts": self.counts,
            "total_bytes": self.total_bytes,
            "repinned": sorted(self.repinned),
            "artifacts": [r.to_dict() for r in self.results],
        }


# ---------------------------------------------------------------------------
# Registry and lockfile
# ---------------------------------------------------------------------------

def load_registry(path: str | Path) -> dict[str, Any]:
    """Read the candidate registry."""
    path = Path(path)
    if not path.exists():
        raise FetchError(f"no registry at {path}")
    data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    candidates = data.get("candidates") or {}
    if not candidates:
        raise FetchError(f"{path} declares no candidates")
    return candidates


def load_lock(path: str | Path) -> dict[str, dict[str, Any]]:
    """Read the checksum lockfile; an absent one is an empty one."""
    path = Path(path)
    if not path.exists():
        return {}
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise FetchError(f"{path} is not valid JSON: {exc}") from exc
    pins = data.get("artifacts")
    if not isinstance(pins, dict):
        raise FetchError(f"{path} has no 'artifacts' object")
    return pins


def write_lock(path: str | Path, pins: dict[str, dict[str, Any]]) -> None:
    """Write the lockfile, sorted so diffs stay readable."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    body = {
        "comment": (
            "Machine-written by `sieve fetch`. Each key is "
            "<candidate_id>/<artifact name>. A download that does not match "
            "its sha256 here is refused, not written. Re-pin deliberately "
            "with `sieve fetch --repin`."
        ),
        "artifacts": {key: pins[key] for key in sorted(pins)},
    }
    path.write_text(json.dumps(body, indent=2) + "\n", encoding="utf-8")


def pin_key(candidate: str, name: str) -> str:
    return f"{candidate}/{name}"


# ---------------------------------------------------------------------------
# Selection
# ---------------------------------------------------------------------------

def selected_artifacts(
    candidates: dict[str, Any],
    only: list[str] | None = None,
) -> list[tuple[str, dict[str, Any]]]:
    """Pair each requested candidate with each of its artifacts.

    A candidate named explicitly but carrying no artifacts is an error: the
    caller asked for something the registry cannot give, and saying so beats
    a silent empty run.
    """
    if only:
        unknown = [key for key in only if key not in candidates]
        if unknown:
            raise FetchError(
                "not in the registry: " + ", ".join(sorted(unknown))
            )
        wanted = {key: candidates[key] for key in only}
        barren = [key for key, spec in wanted.items() if not spec.get("artifacts")]
        if barren:
            raise FetchError(
                "no artifacts recorded for: " + ", ".join(sorted(barren))
                + " — the registry has no URL to follow"
            )
    else:
        wanted = {k: v for k, v in candidates.items() if v.get("artifacts")}

    pairs: list[tuple[str, dict[str, Any]]] = []
    for key, spec in wanted.items():
        for artifact in spec.get("artifacts") or []:
            pairs.append((key, artifact))
    return pairs


def _size_is_plausible(observed: int, approx: int | None) -> bool:
    """Is a fetched size close enough to the one someone measured?"""
    if not approx or approx <= 0:
        return True
    return abs(observed - approx) <= SIZE_TOLERANCE * approx


# ---------------------------------------------------------------------------
# One artifact
# ---------------------------------------------------------------------------

def fetch_artifact(
    candidate: str,
    artifact: dict[str, Any],
    out_dir: Path,
    pins: dict[str, dict[str, Any]],
    client: HttpClient,
    check_only: bool = False,
    force: bool = False,
) -> ArtifactResult:
    """Retrieve or verify one artifact. Never writes a file that fails its pin."""
    name = artifact.get("name")
    url = artifact.get("url")
    if not name or not url:
        return ArtifactResult(
            candidate=candidate, name=name or "?", url=url or "",
            path="", outcome="failed",
            detail="the registry entry has no name or no url",
        )

    target = out_dir / candidate / name
    pin = pins.get(pin_key(candidate, name)) or {}
    expected = pin.get("sha256")
    approx = artifact.get("approx_bytes")

    # Already on disk, and we were not told to re-fetch it.
    if target.exists() and not force:
        observed = sha256_file(target)
        size = target.stat().st_size
        if expected and observed != expected:
            return ArtifactResult(
                candidate=candidate, name=name, url=url, path=str(target),
                outcome="mismatch", bytes=size, sha256=observed,
                expected_sha256=expected,
                detail=(
                    "the file on disk does not match its pin; re-download "
                    "it with --force, or accept the change with --repin"
                ),
            )
        return ArtifactResult(
            candidate=candidate, name=name, url=url, path=str(target),
            outcome="verified" if expected else "cached",
            bytes=size, sha256=observed, expected_sha256=expected,
        )

    if check_only:
        return ArtifactResult(
            candidate=candidate, name=name, url=url, path=str(target),
            outcome="missing" if expected else "failed",
            expected_sha256=expected,
            detail="not on disk" + ("" if expected else " and not pinned"),
        )

    try:
        payload = client.get_bytes(url)
    except AcquisitionError as exc:
        return ArtifactResult(
            candidate=candidate, name=name, url=url, path=str(target),
            outcome="failed", expected_sha256=expected, detail=str(exc),
        )

    observed = hashlib.sha256(payload).hexdigest()

    # The refusal. Nothing reaches the disk until the pin is satisfied.
    if expected and observed != expected:
        return ArtifactResult(
            candidate=candidate, name=name, url=url, path=str(target),
            outcome="mismatch", bytes=len(payload), sha256=observed,
            expected_sha256=expected,
            detail=(
                "the server sent something other than what is pinned; "
                "nothing was written. If the publisher corrected the "
                "deposit, re-pin deliberately with --repin"
            ),
        )

    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(payload)

    detail = None
    if not expected and not _size_is_plausible(len(payload), approx):
        detail = (
            f"{len(payload)} bytes, but the registry records about {approx}; "
            "nothing is pinned, so this cannot be checked further"
        )

    return ArtifactResult(
        candidate=candidate, name=name, url=url, path=str(target),
        outcome="fetched" if expected else "unpinned",
        bytes=len(payload), sha256=observed, expected_sha256=expected,
        detail=detail,
    )


# ---------------------------------------------------------------------------
# Archive members
# ---------------------------------------------------------------------------

def _safe_member_name(name: str) -> str:
    """Reject anything that is not a plain filename.

    The value comes from the curated registry rather than from the archive,
    but a typo must not be able to write outside the candidate's directory.
    """
    if not name or "/" in name or "\\" in name or name in {".", ".."}:
        raise FetchError(f"extract target {name!r} must be a plain filename")
    return name


def _check_extracted(
    candidate: str,
    as_name: str,
    archive: Path,
    target: Path,
    pin: dict[str, Any],
) -> ArtifactResult:
    """Verify an already-extracted member without opening the archive."""
    label = f"{archive.name}!{as_name}"
    expected = pin.get("sha256")
    if not target.exists():
        return ArtifactResult(
            candidate=candidate, name=as_name, url=label, path=str(target),
            outcome="missing" if expected else "failed",
            expected_sha256=expected, detail="not extracted",
        )
    observed = sha256_file(target)
    if expected and observed != expected:
        return ArtifactResult(
            candidate=candidate, name=as_name, url=label, path=str(target),
            outcome="mismatch", bytes=target.stat().st_size, sha256=observed,
            expected_sha256=expected,
            detail="the extracted file does not match its pin",
        )
    return ArtifactResult(
        candidate=candidate, name=as_name, url=label, path=str(target),
        outcome="verified" if expected else "cached",
        bytes=target.stat().st_size, sha256=observed, expected_sha256=expected,
    )


def extract_member(
    candidate: str,
    archive: Path,
    member: str,
    as_name: str,
    out_dir: Path,
    pins: dict[str, dict[str, Any]],
    force: bool = False,
) -> ArtifactResult:
    """Pull one member out of an archive and pin it like any other artifact."""
    import subprocess

    as_name = _safe_member_name(as_name)
    target = out_dir / candidate / as_name
    label = f"{archive.name}!{member}"
    pin = pins.get(pin_key(candidate, as_name)) or {}
    expected = pin.get("sha256")

    if target.exists() and not force:
        observed = sha256_file(target)
        if expected and observed != expected:
            return ArtifactResult(
                candidate=candidate, name=as_name, url=label, path=str(target),
                outcome="mismatch", bytes=target.stat().st_size,
                sha256=observed, expected_sha256=expected,
                detail="the extracted file does not match its pin; "
                       "re-extract with --force",
            )
        return ArtifactResult(
            candidate=candidate, name=as_name, url=label, path=str(target),
            outcome="verified" if expected else "cached",
            bytes=target.stat().st_size, sha256=observed,
            expected_sha256=expected,
        )

    try:
        done = subprocess.run(
            [*EXTRACT_COMMAND, str(archive), member],
            capture_output=True, check=True,
        )
    except FileNotFoundError:
        return ArtifactResult(
            candidate=candidate, name=as_name, url=label, path=str(target),
            outcome="failed",
            detail=f"{EXTRACT_COMMAND[0]} is not installed; cannot open "
                   f"{archive.name}",
        )
    except subprocess.CalledProcessError as exc:
        message = (exc.stderr or b"").decode("utf-8", "replace").strip()
        return ArtifactResult(
            candidate=candidate, name=as_name, url=label, path=str(target),
            outcome="failed",
            detail=f"could not extract {member!r}: {message or exc}",
        )

    payload = done.stdout
    if not payload:
        return ArtifactResult(
            candidate=candidate, name=as_name, url=label, path=str(target),
            outcome="failed",
            detail=f"{member!r} extracted to zero bytes; the archiver may "
                   "not support this archive format",
        )

    observed = hashlib.sha256(payload).hexdigest()
    if expected and observed != expected:
        return ArtifactResult(
            candidate=candidate, name=as_name, url=label, path=str(target),
            outcome="mismatch", bytes=len(payload), sha256=observed,
            expected_sha256=expected,
            detail="the archive yielded something other than what is "
                   "pinned; nothing was written",
        )

    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(payload)
    return ArtifactResult(
        candidate=candidate, name=as_name, url=label, path=str(target),
        outcome="fetched" if expected else "unpinned",
        bytes=len(payload), sha256=observed, expected_sha256=expected,
    )


# ---------------------------------------------------------------------------
# The run
# ---------------------------------------------------------------------------

def fetch_registry(
    registry: str | Path = DEFAULT_REGISTRY,
    out_dir: str | Path = DEFAULT_OUT_DIR,
    lockfile: str | Path = DEFAULT_LOCKFILE,
    only: list[str] | None = None,
    check_only: bool = False,
    force: bool = False,
    repin: bool = False,
    offline: bool = False,
    client: HttpClient | None = None,
) -> FetchReport:
    """Fetch (or verify) every selected artifact and reconcile the lockfile."""
    candidates = load_registry(registry)
    pins = load_lock(lockfile)
    pairs = selected_artifacts(candidates, only)
    if not pairs:
        raise FetchError("nothing selected: no candidate carries an artifact")

    out_path = Path(out_dir)
    http = client or HttpClient(offline=offline)

    report = FetchReport(out_dir=str(out_path), lockfile=str(lockfile))
    for candidate, artifact in pairs:
        result = fetch_artifact(
            candidate, artifact, out_path, pins, http,
            check_only=check_only, force=force,
        )
        report.results.append(result)

        # An archive is only useful once the files the builders name are
        # beside it. Members are declared in the registry, never discovered,
        # so an archive cannot add files nobody asked for.
        members = artifact.get("extract") or []
        if not members or result.outcome in _FAILING:
            continue
        archive = Path(result.path)
        for spec in members:
            as_name = spec.get("as") or spec.get("member", "").rsplit("/", 1)[-1]
            if check_only:
                target = out_path / candidate / _safe_member_name(as_name)
                pinned = pins.get(pin_key(candidate, as_name)) or {}
                report.results.append(
                    _check_extracted(candidate, as_name, archive, target, pinned)
                )
                continue
            report.results.append(
                extract_member(
                    candidate, archive, spec["member"], as_name,
                    out_path, pins, force=force,
                )
            )

    # Record a checksum for anything that arrived without one, and — only when
    # asked — overwrite a pin the server now disagrees with.
    if not check_only:
        for item in report.results:
            if not item.sha256:
                continue
            key = pin_key(item.candidate, item.name)
            if item.outcome == "unpinned" or (repin and item.outcome == "mismatch"):
                pins[key] = {
                    "sha256": item.sha256,
                    "bytes": item.bytes,
                    "url": item.url,
                }
                report.repinned.append(key)
        if report.repinned:
            write_lock(lockfile, pins)
            if repin:
                # A re-pinned mismatch was never written to disk above. Fetch
                # it again now that the pin agrees with the server.
                for index, item in enumerate(list(report.results)):
                    if item.outcome != "mismatch":
                        continue
                    spec = next(
                        (a for a in candidates[item.candidate]["artifacts"]
                         if a.get("name") == item.name),
                        None,
                    )
                    if spec is None:
                        continue
                    fresh = fetch_artifact(
                        item.candidate, spec, out_path, pins, http,
                        check_only=False, force=True,
                    )
                    report.results[index] = fresh

    manifest = out_path / "fetch_manifest.json"
    if not check_only:
        out_path.mkdir(parents=True, exist_ok=True)
        manifest.write_text(
            json.dumps(report.to_dict(), indent=2) + "\n", encoding="utf-8"
        )

    return report


def report_lines(report: FetchReport) -> list[str]:
    """One line per artifact, then a summary. Failures are never summarised away."""
    lines: list[str] = []
    by_candidate: dict[str, list[ArtifactResult]] = {}
    for item in report.results:
        by_candidate.setdefault(item.candidate, []).append(item)

    for candidate in sorted(by_candidate):
        lines.append(candidate)
        for item in by_candidate[candidate]:
            size = f"{item.bytes:,} B" if item.bytes is not None else "-"
            lines.append(f"  {item.outcome:9s} {size:>14s}  {item.name}")
            if item.detail:
                lines.append(f"              {item.detail}")

    counts = report.counts
    shown = ", ".join(
        f"{name} {counts[name]}" for name in OUTCOMES if counts.get(name)
    )
    lines.append("")
    lines.append(f"{shown}  —  {report.total_bytes:,} bytes")
    return lines
