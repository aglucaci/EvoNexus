"""Screening the second valid shape: a table that publishes its denominator.

A prevalence table satisfies constraint 2 by arithmetic rather than by layout.
"k of n tested were positive" states the negatives outright, so a screener that
only looks for a library x lineage grid throws away the one kind of evidence
whose absences are never in doubt.

These tables are aggregate, which is the catch, and the catch is the thing most
likely to be forgotten six months from now: a row is a published study, not a
library. The tests below pin both halves — that the shape is recognised, and
that the warning about grain travels with it.
"""

from __future__ import annotations

import pandas as pd
import pytest

from sieve.acquire.screen import classify_layout, screen_dataframe, screen_path


def _prevalence_frame() -> pd.DataFrame:
    return pd.DataFrame({
        "Country": ["Netherlands", "Spain", "Austria", "France", "China"],
        "Virus": ["SEOV", "SEOV", "SEOV", "SEOV", "SEOV"],
        "Positive rats": [0, 0, 0, 12, 31],
        "Rats tested": [407, 110, 96, 86, 220],
        "Tissue": ["lung", "feces", "lung", "feces", "lung"],
    })


def test_a_prevalence_table_is_suitable():
    res = screen_dataframe(_prevalence_frame(), path="prevalence")
    assert res.layout == "denominator_table"
    assert res.verdict == "suitable"
    assert res.positive_cells == 2
    assert res.explicit_zero_cells == 3


def test_the_grain_warning_travels_with_the_verdict():
    """A `suitable` aggregate table must not look like a library-level one.

    This is the failure that would not announce itself: stacking study rows
    into the same likelihood as library rows fits a model whose units differ
    by three orders of magnitude, and nothing in the output would say so.
    """
    res = screen_dataframe(_prevalence_frame(), path="prevalence")
    assert any("GRAIN WARNING" in n for n in res.notes)
    assert any("never stacked" in n for n in res.notes)


def test_a_derived_percentage_is_not_a_positives_count():
    """`Prevalence (%)` must not be mistaken for the numerator."""
    df = _prevalence_frame().rename(columns={"Positive rats": "Prevalence (%)"})
    layout, detail = classify_layout(df)
    assert "Prevalence (%)" not in detail.get("positive_like_columns", [])
    assert layout != "denominator_table"


def test_more_positives_than_tested_is_undetermined():
    """Two plausible columns that cannot both mean what they say.

    Refusing here is the point: silently treating `n - k` as the negatives
    would manufacture a negative count from columns that are not a pair.
    """
    df = _prevalence_frame()
    df.loc[0, "Positive rats"] = 999
    res = screen_dataframe(df, path="broken")
    assert res.verdict == "undetermined"
    assert "more positives than animals tested" in " ".join(res.reasons)


def test_a_denominator_of_zero_is_not_a_usable_row():
    df = pd.DataFrame({
        "Country": ["A", "B"],
        "Positive": [0, 0],
        "Rats tested": [0, 0],
    })
    res = screen_dataframe(df, path="empty-denominators")
    assert res.verdict == "unsuitable"
    assert "denominator above zero" in " ".join(res.reasons)


# --- reading tables out of an article's own XML ----------------------------

_JATS = """<?xml version="1.0"?>
<article><body>
  <table-wrap id="t1"><caption><p>Prevalence</p></caption><table>
    <thead><tr><th>Country</th><th>Positive</th><th>Rats tested</th></tr></thead>
    <tbody>
      <tr><td>Netherlands</td><td>0</td><td>407</td></tr>
      <tr><td>China</td><td>31</td><td>220</td></tr>
    </tbody>
  </table></table-wrap>
  <table-wrap id="t2"><table>
    <thead><tr><th>Virus</th><th>Family</th></tr></thead>
    <tbody><tr><td>SEOV</td><td>Hantaviridae</td></tr></tbody>
  </table></table-wrap>
</body></article>
"""


def test_tables_are_read_from_jats_xml(tmp_path):
    """Evidence published in the article body, with no supplement to fetch."""
    path = tmp_path / "fulltext.xml"
    path.write_text(_JATS)
    results = screen_path(path)
    assert len(results) == 2
    first = next(r for r in results if r.path.endswith("table1"))
    assert first.verdict == "suitable"
    assert first.n_rows == 2
    assert first.explicit_zero_cells == 1


def test_unparseable_xml_is_undetermined_not_unsuitable(tmp_path):
    """A file we could not read says nothing about the data inside it.

    `unsuitable` is a verdict about a dataset; a broken download is a verdict
    about the download. Collapsing the two is how a blocked retrieval gets
    written up as a defective deposit.
    """
    path = tmp_path / "broken.xml"
    path.write_text("<article><body><table-wrap>")
    results = screen_path(path)
    assert len(results) == 1
    assert results[0].verdict == "undetermined"
    assert "xml" in " ".join(results[0].reasons).lower()


def test_xml_without_tables_is_reported_as_such(tmp_path):
    path = tmp_path / "prose.xml"
    path.write_text("<article><body><p>No tables here.</p></body></article>")
    results = screen_path(path)
    assert len(results) == 1
    assert "table-wrap" in " ".join(results[0].reasons)


@pytest.mark.parametrize("name", ["Rats tested", "Samples", "N tested", "Individuals"])
def test_denominator_column_synonyms(name):
    df = pd.DataFrame({"Country": ["A"], "Positive": [0], name: [50]})
    assert classify_layout(df)[0] == "denominator_table"
