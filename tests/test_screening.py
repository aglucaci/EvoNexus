"""The constraint-2 screener.

The two controls that matter are real files, not synthetic ones: Xin et al.'s
matrix must screen as suitable and BtCN-Virome's metadata must not. Those live
outside the repo, so the equivalent *shapes* are reconstructed here.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from sieve.acquire.screen import (
    classify_layout,
    screen_dataframe,
    screen_path,
    screen_report_markdown,
)


def _detection_matrix(n_virus=76, n_sample=653, zero_fraction=0.977, seed=0):
    """A lineage x sample matrix shaped like fig2_RPM_Table.csv."""
    rng = np.random.default_rng(seed)
    cells = rng.random((n_virus, n_sample))
    values = np.where(cells < zero_fraction, 0.0, rng.random((n_virus, n_sample)) * 500)
    cols = [f"M2112DBH{i:03d}" for i in range(n_sample)]
    return pd.DataFrame(values, columns=cols,
                        index=[f"Virus {i}" for i in range(n_virus)])


def _covariate_table():
    """A pool x covariate table shaped like BtCN-Virome's intestine.txt."""
    rng = np.random.default_rng(1)
    names = ["tv", "srs10", "H10", "hurs10", "pet10", "pr10", "rsds10", "sfcwind10",
             "tas10", "tasmax10", "tasmin10", "vpd10", "nt", "sl", "gm", "cy", "sy",
             "bx", "ld", "btsm", "sd"]
    data = {n: rng.random(27) for n in names}
    data["Pool_code"] = [f"P{i:03d}" for i in range(27)]
    return pd.DataFrame(data)


# --- the two controls ------------------------------------------------------


def test_zero_inclusive_matrix_is_suitable():
    res = screen_dataframe(_detection_matrix())
    assert res.layout == "wide_matrix"
    assert res.verdict == "suitable"
    assert res.zero_fraction > 0.9


def test_covariate_table_is_not_a_detection_matrix():
    """21 numeric columns of climate and land cover are not detection cells.

    This is the failure that matters: a 'mostly numeric columns' rule calls
    this a matrix, runs the zero-rate test on land-cover proportions and
    returns a confident, meaningless verdict.
    """
    res = screen_dataframe(_covariate_table())
    assert res.layout == "annotation_only"
    assert res.verdict == "unsuitable"
    assert res.zero_fraction is None


# --- the shapes that must be rejected --------------------------------------


def test_positives_only_matrix_is_unsuitable():
    """Every cell positive means absence was never recorded."""
    df = _detection_matrix(n_virus=20, n_sample=40, zero_fraction=0.0)
    res = screen_dataframe(df)
    assert res.verdict == "unsuitable"
    assert "no explicit zeros" in " ".join(res.reasons)


def test_long_detection_table_is_unsuitable():
    df = pd.DataFrame({
        "library_id": [f"L{i}" for i in range(60)],
        "virus_name": ["Rodent astrovirus 1"] * 60,
        "rpm": np.linspace(1, 100, 60),
    })
    layout, _ = classify_layout(df)
    assert layout == "long_detections"
    res = screen_dataframe(df)
    assert res.verdict == "unsuitable"
    assert "never tested" in " ".join(res.reasons)


def test_sparse_matrix_is_undetermined_not_suitable():
    """A low zero rate is a reason to look, not a reason to proceed."""
    res = screen_dataframe(_detection_matrix(n_virus=30, n_sample=40, zero_fraction=0.2))
    assert res.verdict == "undetermined"


def test_empty_table_is_unsuitable():
    assert screen_dataframe(pd.DataFrame()).verdict == "unsuitable"


# --- covariate reporting ---------------------------------------------------


def test_missing_covariates_are_reported_even_when_suitable():
    res = screen_dataframe(_detection_matrix(n_virus=12, n_sample=30))
    assert res.verdict == "suitable"
    assert not res.has_depth_column
    assert "depth" in " ".join(res.notes)


def test_covariate_columns_are_named_when_present():
    df = _detection_matrix(n_virus=12, n_sample=30)
    df["read_depth"] = 1_000_000
    df["habitat"] = "settlement"
    df["host_species"] = "Rattus norvegicus"
    res = screen_dataframe(df)
    assert res.has_depth_column and res.has_habitat_column and res.has_host_column
    assert "read_depth" in res.depth_columns


# --- file handling ---------------------------------------------------------


def test_missing_file_is_undetermined_not_an_exception():
    res = screen_path("/nonexistent/path/to/table.csv")
    assert len(res) == 1 and res[0].verdict == "undetermined"


def test_unparseable_file_is_undetermined(tmp_path):
    bad = tmp_path / "broken.csv"
    bad.write_bytes(b"\x00\x01\x02 not a table at all \xff\xfe")
    res = screen_path(bad)
    assert res[0].verdict in {"undetermined", "unsuitable"}


def test_directory_screens_every_table(tmp_path):
    _detection_matrix(n_virus=12, n_sample=30).to_csv(tmp_path / "matrix.csv")
    _covariate_table().to_csv(tmp_path / "covariates.csv", index=False)
    res = screen_path(tmp_path)
    assert len(res) == 2
    assert {r.verdict for r in res} == {"suitable", "unsuitable"}


def test_result_is_json_serializable():
    import json
    json.dumps(screen_dataframe(_detection_matrix(n_virus=5, n_sample=20)).to_dict())


def test_report_states_what_a_verdict_does_not_mean():
    """A 'suitable' verdict is about shape only; the report must say so."""
    md = screen_report_markdown([screen_dataframe(_detection_matrix(n_virus=8, n_sample=25))])
    assert "does not mean" in md.lower()
    assert "shape" in md.lower()


@pytest.mark.parametrize("blank", ["", "NA", "n/a", "ND", "unknown"])
def test_blank_markers_are_not_counted_as_absence(blank):
    """A blank is 'not recorded', which is the opposite of a recorded zero."""
    df = pd.DataFrame({f"S{i:03d}": [blank] * 4 for i in range(20)})
    res = screen_dataframe(df)
    assert res.verdict != "suitable"


# --- the scan runner -------------------------------------------------------


def _registry(**over):
    cfg = {
        "controls": {"positive": {"name": "good", "expect": "suitable", "note": "n"}},
        "candidates": {
            "fetchable": {"status": "reachable", "title": "T", "urban_arm": True,
                          "artifacts": [{"url": "https://example.invalid/x.csv",
                                         "name": "x.csv"}]},
            "blocked_one": {"status": "blocked", "title": "B",
                            "artifacts": [{"url": "https://example.invalid/y.xlsx",
                                           "name": "y.xlsx"}]},
            "rejected": {"status": "literature_only", "title": "R",
                         "rejected_because": "no comparison arm"},
        },
    }
    cfg.update(over)
    return cfg


def test_scan_never_fetches_a_blocked_host(tmp_path):
    """A host that refuses automated retrieval is respected, not retried."""
    from sieve.acquire.screen import scan_candidates

    class Boom:
        def download(self, url, dest):
            raise AssertionError(f"must not fetch {url}")

    summary = scan_candidates(_registry(), tmp_path, client=Boom())
    blocked = summary["candidates"]["blocked_one"]
    assert blocked["action"] == "not retrieved"
    assert "refuses automated retrieval" in blocked["reason"]


def test_scan_offline_fetches_nothing(tmp_path):
    from sieve.acquire.screen import scan_candidates

    class Boom:
        def download(self, url, dest):
            raise AssertionError("offline scan must not fetch")

    summary = scan_candidates(_registry(), tmp_path, client=Boom(), offline=True)
    assert summary["n_screened"] == 0


def test_scan_keeps_each_candidate_in_its_own_directory(tmp_path):
    """Two untrusted deposits must never be able to overwrite each other."""
    from sieve.acquire.screen import scan_candidates

    recorded = {}

    class Client:
        def download(self, url, dest):
            from pathlib import Path
            recorded[url] = Path(dest)
            Path(dest).parent.mkdir(parents=True, exist_ok=True)
            _detection_matrix(n_virus=6, n_sample=20).to_csv(dest)

    scan_candidates(_registry(), tmp_path, client=Client())
    for url, dest in recorded.items():
        assert dest.parent.name == "fetchable", url


def test_scan_records_why_a_dataset_was_rejected(tmp_path):
    from sieve.acquire.screen import scan_candidates
    summary = scan_candidates(_registry(), tmp_path, client=None)
    assert summary["candidates"]["rejected"]["rejected_because"] == "no comparison arm"


def test_scan_survives_a_refusing_host(tmp_path):
    """A download failure is data about the source, not a crash."""
    from sieve.acquire.screen import scan_candidates

    class Refusing:
        def download(self, url, dest):
            raise RuntimeError("403 Forbidden")

    summary = scan_candidates(_registry(), tmp_path, client=Refusing())
    arts = summary["candidates"]["fetchable"]["artifacts"]
    assert arts[0]["status"] == "unavailable" and "403" in arts[0]["error"]


def test_scan_report_names_the_controls(tmp_path):
    from sieve.acquire.screen import scan_candidates, scan_report_markdown
    cfg = _registry()
    md = scan_report_markdown(scan_candidates(cfg, tmp_path, client=None), cfg)
    assert "Controls" in md and "regressed" in md


def test_shipped_registry_is_well_formed():
    """Every candidate needs a status the scan knows how to act on."""
    from sieve.core.config import load_config
    cfg = load_config("screening_candidates")
    known = {"verified_suitable", "verified_unsuitable", "reachable", "blocked",
             "no_artifact", "literature_only"}
    for name, spec in cfg["candidates"].items():
        assert spec.get("status") in known, f"{name}: {spec.get('status')}"
        assert spec.get("title"), f"{name} has no title"
        if spec["status"] in {"reachable", "verified_suitable"}:
            continue
        assert spec.get("rejected_because") or spec.get("note"), \
            f"{name} is not usable but records no reason"
