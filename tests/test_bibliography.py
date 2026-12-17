"""Tests for the study-list builder.

The module's whole point is that it does not invent anything, so most of
these tests are about what it refuses to claim: a year is not a sample size,
a background sentence is not a method, and a value read out of prose is never
presented as one we counted.

Nothing here touches the network. Records are built offline or from
hand-written dictionaries.
"""

from __future__ import annotations

import pytest
import yaml

from sieve.acquire.bibliography import (
    BibliographyError,
    StudyRecord,
    extract_methods,
    extract_sample_size,
    records_from_registry,
    run_bibliography,
    write_docx,
)

docx = pytest.importorskip("docx", reason="python-docx is needed for Word output")


# ---------------------------------------------------------------------------
# Sample size
# ---------------------------------------------------------------------------


def test_sample_size_is_read_from_prose():
    assert extract_sample_size("We sequenced 239 pooled libraries.") == "239 libraries"


def test_sample_size_handles_thousands_separators():
    text = "A total of 1,941 game animals were sampled across China."
    assert extract_sample_size(text) == "1,941 animals"


def test_a_bare_year_is_not_a_sample_size():
    """`n = 2019` is plausible; a lone 2019 beside no unit is a year."""
    assert extract_sample_size("Sampling ran from 2019 (n = 2019) onwards.") is None


def test_a_year_with_a_unit_is_still_a_sample_size():
    text = "We screened 2019 rodents between 2020 and 2022."
    assert extract_sample_size(text) == "2,019 rodents"


def test_libraries_outrank_animals_when_both_are_present():
    """The library is the modelling unit, so it is the one worth reporting."""
    text = "We built 68 libraries from 1,072 animals."
    assert extract_sample_size(text) == "68 libraries"


def test_no_abstract_means_no_sample_size():
    assert extract_sample_size(None) is None
    assert extract_sample_size("") is None


def test_single_digit_counts_are_ignored():
    """Two-digit minimum: '3 rats' in an abstract is almost never the n."""
    assert extract_sample_size("We examined 3 rats.") is None


# ---------------------------------------------------------------------------
# Methods
# ---------------------------------------------------------------------------


def test_background_sentences_are_not_reported_as_methods():
    abstract = (
        "To date, metagenomic surveys have focused on viruses. "
        "We employed a metatranscriptomics approach across 2408 samples."
    )
    methods = extract_methods(abstract)
    assert len(methods) == 1
    assert methods[0].startswith("We employed")


def test_conclusions_are_not_reported_as_methods():
    abstract = (
        "Rodents were trapped at 21 sites and sequenced. "
        "Collectively, these data provide insights into pathogen diversity."
    )
    methods = extract_methods(abstract)
    assert all(not m.startswith("Collectively") for m in methods)


def test_methods_keep_their_order_in_the_abstract():
    abstract = (
        "Rodents were trapped at 21 sites. "
        "Unrelated filler sentence about geography. "
        "We sequenced each library to a depth of 10 million reads."
    )
    methods = extract_methods(abstract)
    assert methods == [
        "Rodents were trapped at 21 sites.",
        "We sequenced each library to a depth of 10 million reads.",
    ]


def test_an_abstract_with_no_methods_yields_nothing():
    assert extract_methods("A short commentary on policy.") == []


# ---------------------------------------------------------------------------
# What the record claims
# ---------------------------------------------------------------------------


def test_a_counted_sample_size_is_trusted_and_an_extracted_one_is_not():
    counted = StudyRecord(key="k", curated_sample_size="68 libraries, counted")
    text, trusted = counted.sample_size_line()
    assert trusted is True
    assert "CHECK" not in text

    guessed = StudyRecord(key="k", extracted_sample_size="68 libraries")
    text, trusted = guessed.sample_size_line()
    assert trusted is False
    assert "CHECK" in text


def test_a_curated_size_wins_over_an_extracted_one():
    record = StudyRecord(
        key="k",
        curated_sample_size="36 libraries after the overlap gate",
        extracted_sample_size="68 libraries",
    )
    text, trusted = record.sample_size_line()
    assert trusted is True
    assert "36 libraries" in text
    assert "68" not in text


def test_a_record_with_no_metadata_says_so_rather_than_inventing_one():
    reference = StudyRecord(key="mystery_study").reference()
    assert "no citation metadata retrieved" in reference
    assert "mystery_study" in reference


def test_a_partial_record_names_the_missing_piece():
    record = StudyRecord(key="k", authors=["Doe Jane"], year=2026, title="A study")
    reference = record.reference()
    assert "no journal retrieved" in reference


def test_four_authors_become_et_al():
    record = StudyRecord(
        key="k",
        authors=["A One", "B Two", "C Three", "D Four"],
        title="T",
        journal="J",
        year=2026,
    )
    assert record.reference().startswith("A One et al.")


def test_three_authors_are_all_named():
    record = StudyRecord(
        key="k", authors=["A One", "B Two", "C Three"], title="T", journal="J"
    )
    assert "C Three" in record.reference()


# ---------------------------------------------------------------------------
# Registry input
# ---------------------------------------------------------------------------


@pytest.fixture
def tiny_registry(tmp_path):
    path = tmp_path / "registry.yaml"
    path.write_text(
        yaml.safe_dump(
            {
                "schema_version": 1,
                "candidates": {
                    "keep_me": {
                        "status": "verified_suitable",
                        "title": "A usable study",
                        "grain": "library",
                        "habitat_axis": "settlement vs greenspace",
                        "sample_size": "37 libraries, counted",
                        "note": "Screened and kept.",
                    },
                    "skip_me": {
                        "status": "literature_only",
                        "title": "Nothing to screen",
                    },
                },
            }
        ),
        encoding="utf-8",
    )
    return path


def test_registry_entries_become_records_offline(tiny_registry):
    records = records_from_registry(tiny_registry, offline=True)
    assert len(records) == 2
    keep = next(r for r in records if r.key == "keep_me")
    assert keep.title == "A usable study"
    assert keep.curated_sample_size == "37 libraries, counted"
    assert keep.problems, "offline records must declare that nothing was retrieved"


def test_statuses_can_be_excluded(tiny_registry):
    records = records_from_registry(
        tiny_registry, exclude_statuses={"literature_only"}, offline=True
    )
    assert [r.key for r in records] == ["keep_me"]


def test_only_restricts_to_named_candidates(tiny_registry):
    records = records_from_registry(
        tiny_registry, include={"skip_me"}, offline=True
    )
    assert [r.key for r in records] == ["skip_me"]


def test_an_empty_registry_is_refused(tmp_path):
    path = tmp_path / "empty.yaml"
    path.write_text("schema_version: 1\n", encoding="utf-8")
    with pytest.raises(BibliographyError, match="no candidates"):
        records_from_registry(path, offline=True)


# ---------------------------------------------------------------------------
# Word output
# ---------------------------------------------------------------------------


def test_the_document_is_written_and_reads_back(tmp_path, tiny_registry):
    out = tmp_path / "studies.docx"
    report = run_bibliography(
        out=out, registry=tiny_registry, offline=True, title="Test list"
    )
    assert out.exists()
    assert report["records"] == 2
    assert report["sample_size_checked"] == 1

    document = docx.Document(str(out))
    text = "\n".join(p.text for p in document.paragraphs)
    assert "Test list" in text
    assert "A usable study" in text
    assert "37 libraries, counted" in text
    assert "Screened and kept." in text


def test_the_document_states_its_own_provenance_rules(tmp_path, tiny_registry):
    """A reader must be able to tell a counted number from a guessed one."""
    out = tmp_path / "studies.docx"
    run_bibliography(out=out, registry=tiny_registry, offline=True)
    text = "\n".join(p.text for p in docx.Document(str(out)).paragraphs)
    assert "CHECK" in text
    assert "Crossref" in text


def test_a_record_with_nothing_but_a_key_still_produces_a_section(tmp_path):
    out = tmp_path / "bare.docx"
    write_docx([StudyRecord(key="unknown_study")], out)
    text = "\n".join(p.text for p in docx.Document(str(out)).paragraphs)
    assert "unknown_study" in text
    assert "no citation metadata retrieved" in text


def test_identifiers_are_required_when_no_registry_is_given(tmp_path):
    with pytest.raises(BibliographyError, match="No identifiers"):
        run_bibliography(out=tmp_path / "x.docx", offline=True)


def test_nested_output_directories_are_created(tmp_path, tiny_registry):
    out = tmp_path / "a" / "b" / "studies.docx"
    run_bibliography(out=out, registry=tiny_registry, offline=True)
    assert out.exists()
