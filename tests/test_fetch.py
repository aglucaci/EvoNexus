"""Tests for the deposit fetcher.

The fetcher exists to make a claim that the rest of the pipeline relies on:
*this file on disk is the file the analysis was validated against*. So most
of what follows is about the refusal. A download that does not match its pin
must not reach the disk, a file already on disk that drifts from its pin must
be reported rather than used, and neither may be healed as a side effect of
an ordinary fetch — re-pinning is deliberate or it is worthless.

The second theme is that *unverified is not verified*. An artifact with no
checksum on record is reported as ``unpinned``/``cached`` and drives the run
status to ``unverified``, never to ``ok``.

No test here touches the network: every one drives a stub client.
"""

from __future__ import annotations

import hashlib
import json

import pytest
import yaml

from sieve.acquire.fetch import (
    SIZE_TOLERANCE,
    FetchError,
    fetch_artifact,
    fetch_registry,
    load_lock,
    load_registry,
    pin_key,
    report_lines,
    selected_artifacts,
    write_lock,
)
from sieve.acquire.sources import AcquisitionError

PAYLOAD = b"library,virus,rpm\nL1,V1,12.5\n"
DIGEST = hashlib.sha256(PAYLOAD).hexdigest()
OTHER = b"something else entirely"
OTHER_DIGEST = hashlib.sha256(OTHER).hexdigest()


class StubClient:
    """Serves canned bytes and counts calls, so caching can be observed."""

    def __init__(self, body: bytes = PAYLOAD, fail: bool = False):
        self.body = body
        self.fail = fail
        self.calls: list[str] = []

    def get_bytes(self, url: str) -> bytes:
        self.calls.append(url)
        if self.fail:
            raise AcquisitionError(f"offline mode: refusing to fetch {url}")
        return self.body


ARTIFACT = {"url": "https://example.invalid/t.csv", "name": "t.csv",
            "approx_bytes": len(PAYLOAD)}


@pytest.fixture
def registry_file(tmp_path):
    """A two-candidate registry, one of which carries no artifact."""
    body = {
        "candidates": {
            "alpha": {"artifacts": [dict(ARTIFACT)]},
            "beta": {"artifacts": [
                {"url": "https://example.invalid/b.csv", "name": "b.csv"},
            ]},
            "gamma": {"status": "literature_only"},
        }
    }
    path = tmp_path / "registry.yaml"
    path.write_text(yaml.safe_dump(body), encoding="utf-8")
    return path


# ---------------------------------------------------------------------------
# Registry and lockfile
# ---------------------------------------------------------------------------

def test_a_missing_registry_is_an_error(tmp_path):
    with pytest.raises(FetchError, match="no registry"):
        load_registry(tmp_path / "nope.yaml")


def test_a_registry_with_no_candidates_is_an_error(tmp_path):
    path = tmp_path / "empty.yaml"
    path.write_text("candidates: {}\n", encoding="utf-8")
    with pytest.raises(FetchError, match="no candidates"):
        load_registry(path)


def test_an_absent_lockfile_is_an_empty_one(tmp_path):
    assert load_lock(tmp_path / "none.json") == {}


def test_a_corrupt_lockfile_is_an_error_not_an_empty_one(tmp_path):
    path = tmp_path / "lock.json"
    path.write_text("{not json", encoding="utf-8")
    with pytest.raises(FetchError, match="not valid JSON"):
        load_lock(path)


def test_a_lockfile_without_artifacts_is_an_error(tmp_path):
    path = tmp_path / "lock.json"
    path.write_text('{"comment": "hi"}', encoding="utf-8")
    with pytest.raises(FetchError, match="no 'artifacts'"):
        load_lock(path)


def test_the_lockfile_round_trips_and_sorts(tmp_path):
    path = tmp_path / "lock.json"
    write_lock(path, {"z/b": {"sha256": "2"}, "a/b": {"sha256": "1"}})
    assert list(load_lock(path)) == ["a/b", "z/b"]


# ---------------------------------------------------------------------------
# Selection
# ---------------------------------------------------------------------------

def test_the_default_selection_skips_candidates_with_no_artifact(registry_file):
    pairs = selected_artifacts(load_registry(registry_file))
    assert {c for c, _ in pairs} == {"alpha", "beta"}


def test_naming_an_unknown_candidate_is_an_error(registry_file):
    with pytest.raises(FetchError, match="not in the registry"):
        selected_artifacts(load_registry(registry_file), only=["delta"])


def test_naming_a_candidate_with_no_artifact_is_an_error(registry_file):
    """Asking for something the registry cannot give beats an empty run."""
    with pytest.raises(FetchError, match="no artifacts recorded"):
        selected_artifacts(load_registry(registry_file), only=["gamma"])


# ---------------------------------------------------------------------------
# One artifact: the refusal
# ---------------------------------------------------------------------------

def test_an_unpinned_download_is_kept_but_reported_as_unpinned(tmp_path):
    client = StubClient()
    result = fetch_artifact("alpha", ARTIFACT, tmp_path, {}, client)
    assert result.outcome == "unpinned"
    assert result.sha256 == DIGEST
    assert (tmp_path / "alpha" / "t.csv").read_bytes() == PAYLOAD


def test_a_download_matching_its_pin_is_fetched(tmp_path):
    pins = {pin_key("alpha", "t.csv"): {"sha256": DIGEST}}
    result = fetch_artifact("alpha", ARTIFACT, tmp_path, pins, StubClient())
    assert result.outcome == "fetched"
    assert (tmp_path / "alpha" / "t.csv").exists()


def test_a_download_failing_its_pin_is_never_written(tmp_path):
    """The central refusal: a mismatch leaves nothing on disk."""
    pins = {pin_key("alpha", "t.csv"): {"sha256": DIGEST}}
    result = fetch_artifact("alpha", ARTIFACT, tmp_path, pins,
                            StubClient(body=OTHER))
    assert result.outcome == "mismatch"
    assert result.sha256 == OTHER_DIGEST
    assert result.expected_sha256 == DIGEST
    assert not (tmp_path / "alpha" / "t.csv").exists()


def test_a_mismatch_names_repin_rather_than_doing_it(tmp_path):
    pins = {pin_key("alpha", "t.csv"): {"sha256": DIGEST}}
    result = fetch_artifact("alpha", ARTIFACT, tmp_path, pins,
                            StubClient(body=OTHER))
    assert "--repin" in (result.detail or "")
    assert pins[pin_key("alpha", "t.csv")]["sha256"] == DIGEST


def test_a_file_already_on_disk_is_not_downloaded_again(tmp_path):
    target = tmp_path / "alpha" / "t.csv"
    target.parent.mkdir(parents=True)
    target.write_bytes(PAYLOAD)
    pins = {pin_key("alpha", "t.csv"): {"sha256": DIGEST}}
    client = StubClient()
    result = fetch_artifact("alpha", ARTIFACT, tmp_path, pins, client)
    assert result.outcome == "verified"
    assert client.calls == []


def test_a_file_on_disk_with_no_pin_is_cached_not_verified(tmp_path):
    target = tmp_path / "alpha" / "t.csv"
    target.parent.mkdir(parents=True)
    target.write_bytes(PAYLOAD)
    result = fetch_artifact("alpha", ARTIFACT, tmp_path, {}, StubClient())
    assert result.outcome == "cached"


def test_a_file_on_disk_that_drifted_from_its_pin_is_a_mismatch(tmp_path):
    target = tmp_path / "alpha" / "t.csv"
    target.parent.mkdir(parents=True)
    target.write_bytes(OTHER)
    pins = {pin_key("alpha", "t.csv"): {"sha256": DIGEST}}
    result = fetch_artifact("alpha", ARTIFACT, tmp_path, pins, StubClient())
    assert result.outcome == "mismatch"
    assert "--force" in (result.detail or "")


def test_force_re_downloads_a_file_that_is_already_present(tmp_path):
    target = tmp_path / "alpha" / "t.csv"
    target.parent.mkdir(parents=True)
    target.write_bytes(OTHER)
    pins = {pin_key("alpha", "t.csv"): {"sha256": DIGEST}}
    client = StubClient()
    result = fetch_artifact("alpha", ARTIFACT, tmp_path, pins, client,
                            force=True)
    assert result.outcome == "fetched"
    assert client.calls == [ARTIFACT["url"]]
    assert target.read_bytes() == PAYLOAD


def test_check_only_never_downloads(tmp_path):
    pins = {pin_key("alpha", "t.csv"): {"sha256": DIGEST}}
    client = StubClient()
    result = fetch_artifact("alpha", ARTIFACT, tmp_path, pins, client,
                            check_only=True)
    assert result.outcome == "missing"
    assert client.calls == []


def test_check_only_on_an_unpinned_absent_file_is_a_failure(tmp_path):
    result = fetch_artifact("alpha", ARTIFACT, tmp_path, {}, StubClient(),
                            check_only=True)
    assert result.outcome == "failed"


def test_a_retrieval_error_is_reported_not_raised(tmp_path):
    result = fetch_artifact("alpha", ARTIFACT, tmp_path, {},
                            StubClient(fail=True))
    assert result.outcome == "failed"
    assert "refusing to fetch" in (result.detail or "")


def test_an_artifact_with_no_url_is_a_failure(tmp_path):
    result = fetch_artifact("alpha", {"name": "t.csv"}, tmp_path, {},
                            StubClient())
    assert result.outcome == "failed"
    assert "no name or no url" in (result.detail or "")


# ---------------------------------------------------------------------------
# The weak size check
# ---------------------------------------------------------------------------

def test_a_wildly_wrong_size_is_reported_when_nothing_is_pinned(tmp_path):
    """The check that caught a JSON listing saved under a .zip name."""
    artifact = dict(ARTIFACT, approx_bytes=len(PAYLOAD) * 10)
    result = fetch_artifact("alpha", artifact, tmp_path, {}, StubClient())
    assert result.outcome == "unpinned"
    assert "but the registry records about" in (result.detail or "")


def test_a_small_size_drift_is_not_reported(tmp_path):
    inside = int(len(PAYLOAD) * (1 + SIZE_TOLERANCE / 2))
    artifact = dict(ARTIFACT, approx_bytes=inside)
    result = fetch_artifact("alpha", artifact, tmp_path, {}, StubClient())
    assert result.detail is None


def test_the_size_check_is_skipped_once_a_checksum_exists(tmp_path):
    """A pin is a stronger claim; the weak signal adds nothing beside it."""
    artifact = dict(ARTIFACT, approx_bytes=len(PAYLOAD) * 10)
    pins = {pin_key("alpha", "t.csv"): {"sha256": DIGEST}}
    result = fetch_artifact("alpha", artifact, tmp_path, pins, StubClient())
    assert result.outcome == "fetched"
    assert result.detail is None


# ---------------------------------------------------------------------------
# The whole run
# ---------------------------------------------------------------------------

def test_a_first_run_pins_everything_and_writes_a_manifest(registry_file, tmp_path):
    out = tmp_path / "ext"
    lock = tmp_path / "lock.json"
    report = fetch_registry(registry_file, out, lock, client=StubClient())

    assert report.status == "unverified"
    assert report.counts == {"unpinned": 2}
    assert report.total_bytes == len(PAYLOAD) * 2
    assert set(load_lock(lock)) == {"alpha/t.csv", "beta/b.csv"}

    manifest = json.loads((out / "fetch_manifest.json").read_text())
    assert manifest["status"] == "unverified"
    assert len(manifest["artifacts"]) == 2


def test_a_second_run_verifies_instead_of_downloading(registry_file, tmp_path):
    out, lock = tmp_path / "ext", tmp_path / "lock.json"
    fetch_registry(registry_file, out, lock, client=StubClient())
    client = StubClient()
    report = fetch_registry(registry_file, out, lock, client=client)
    assert report.status == "ok"
    assert report.counts == {"verified": 2}
    assert client.calls == []


def test_a_changed_deposit_fails_the_run_and_stays_unchanged(registry_file, tmp_path):
    out, lock = tmp_path / "ext", tmp_path / "lock.json"
    fetch_registry(registry_file, out, lock, client=StubClient())

    report = fetch_registry(registry_file, out, lock, force=True,
                            client=StubClient(body=OTHER))
    assert report.status == "failed"
    assert {r.outcome for r in report.failures()} == {"mismatch"}
    assert (out / "alpha" / "t.csv").read_bytes() == PAYLOAD
    assert load_lock(lock)["alpha/t.csv"]["sha256"] == DIGEST


def test_repin_accepts_the_change_and_then_writes_the_file(registry_file, tmp_path):
    out, lock = tmp_path / "ext", tmp_path / "lock.json"
    fetch_registry(registry_file, out, lock, client=StubClient())

    report = fetch_registry(registry_file, out, lock, force=True, repin=True,
                            client=StubClient(body=OTHER))
    assert report.status == "ok"
    assert (out / "alpha" / "t.csv").read_bytes() == OTHER
    assert load_lock(lock)["alpha/t.csv"]["sha256"] == OTHER_DIGEST


def test_check_only_writes_no_manifest_and_no_lockfile(registry_file, tmp_path):
    out, lock = tmp_path / "ext", tmp_path / "lock.json"
    report = fetch_registry(registry_file, out, lock, check_only=True,
                            client=StubClient())
    assert report.status == "failed"
    assert not lock.exists()
    assert not (out / "fetch_manifest.json").exists()


def test_only_restricts_the_run(registry_file, tmp_path):
    report = fetch_registry(registry_file, tmp_path / "ext",
                            tmp_path / "lock.json", only=["alpha"],
                            client=StubClient())
    assert [r.candidate for r in report.results] == ["alpha"]


def test_offline_fails_rather_than_inventing_a_file(registry_file, tmp_path):
    report = fetch_registry(registry_file, tmp_path / "ext",
                            tmp_path / "lock.json",
                            client=StubClient(fail=True))
    assert report.status == "failed"
    assert not (tmp_path / "ext" / "alpha" / "t.csv").exists()


def test_the_report_names_every_artifact_and_its_outcome(registry_file, tmp_path):
    report = fetch_registry(registry_file, tmp_path / "ext",
                            tmp_path / "lock.json", client=StubClient())
    text = "\n".join(report_lines(report))
    assert "alpha" in text and "beta" in text
    assert "unpinned" in text


# ---------------------------------------------------------------------------
# Guards on the real registry and lockfile
# ---------------------------------------------------------------------------

def test_every_real_artifact_has_a_name_and_a_url(repo_root):
    candidates = load_registry(repo_root / "config" / "screening_candidates.yaml")
    for key, spec in candidates.items():
        for artifact in spec.get("artifacts") or []:
            assert artifact.get("url"), f"{key}: artifact with no url"
            assert artifact.get("name"), f"{key}: artifact with no name"


def test_real_artifact_names_are_unique_within_a_candidate(repo_root):
    """Two artifacts sharing a name would overwrite each other on disk."""
    candidates = load_registry(repo_root / "config" / "screening_candidates.yaml")
    for key, spec in candidates.items():
        names = [a.get("name") for a in spec.get("artifacts") or []]
        assert len(names) == len(set(names)), f"{key}: duplicate artifact name"


def test_the_committed_lockfile_matches_the_registry(repo_root):
    """A pin for an artifact the registry no longer lists is a stale lock."""
    lock_path = repo_root / "config" / "deposits.lock.json"
    if not lock_path.exists():
        pytest.skip("no lockfile committed yet")
    candidates = load_registry(repo_root / "config" / "screening_candidates.yaml")
    known = set()
    for key, spec in candidates.items():
        for artifact in spec.get("artifacts") or []:
            known.add(pin_key(key, artifact["name"]))
            for member in artifact.get("extract") or []:
                known.add(pin_key(key, member["as"]))
    assert set(load_lock(lock_path)) <= known


def test_every_real_pin_records_a_url_and_a_size(repo_root):
    lock_path = repo_root / "config" / "deposits.lock.json"
    if not lock_path.exists():
        pytest.skip("no lockfile committed yet")
    for key, pin in load_lock(lock_path).items():
        assert len(pin.get("sha256") or "") == 64, f"{key}: bad sha256"
        assert pin.get("bytes"), f"{key}: no size"
        assert pin.get("url"), f"{key}: no url"
