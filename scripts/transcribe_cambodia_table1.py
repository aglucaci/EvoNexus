"""Transcribe Table 1 of the Cambodia rodent-interface study.

Hul et al., "Burden of rodent-borne viruses in rodents and zoonotic risk in
humans in Cambodia" (preprint, retrieved as
`data/external/cambodia_rodent_interfaces/cambodia_preprint.xml`).

Why this deposit is here at all
-------------------------------
Table 1 publishes the three things this project insists on: the positives,
the number of animals actually screened behind every cell, and explicit
zeros rather than blanks. Nine of its eighteen cells are a screened zero --
hantavirus and HEV-C were looked for in semi-urban and rural rodents and
found in none of them, and arenavirus in rural rodents in the rainy season -- and a deposit that reports those as absences rather than
omitting the rows is exactly what makes a habitat contrast estimable.

The unit is a published habitat stratum, not a sequencing library, so this
cannot be pooled with He or Xiang. It is the same shape as the Shandong
deposit and goes down the same path: see `scripts/analyze_cambodia.py`.

What the authors call an "interface" is a level of an urbanization gradient:
urban is Phnom Penh, rural is village and farmland. `rural` is therefore
NOT wilderness, and the non-built arm here is a weaker version of the one
the estimand asks for -- the same caveat the Shandong deposit carries.

Every number below is typed from the published table. Nothing is derived
from another source, and the assertions check the transcription against
totals the paper states independently in its own abstract.

Run:  python scripts/transcribe_cambodia_table1.py
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

# Denominators: animals screened per interface per season, from the column
# headers of Table 1.
SCREENED = {
    ("urban", "rainy"): 114, ("urban", "dry"): 168,
    ("semi_urban", "rainy"): 137, ("semi_urban", "dry"): 89,
    ("rural", "rainy"): 85, ("rural", "dry"): 157,
}

# Positives per pathogen per interface per season, from the body of Table 1.
# A zero here is a screened zero, not a blank: the paper prints "0 (0%)".
POSITIVE = {
    ("arenavirus", "urban", "rainy"): 3,
    ("arenavirus", "urban", "dry"): 4,
    ("arenavirus", "semi_urban", "rainy"): 23,
    ("arenavirus", "semi_urban", "dry"): 4,
    ("arenavirus", "rural", "rainy"): 0,
    ("arenavirus", "rural", "dry"): 5,
    ("hantavirus", "urban", "rainy"): 13,
    ("hantavirus", "urban", "dry"): 12,
    ("hantavirus", "semi_urban", "rainy"): 0,
    ("hantavirus", "semi_urban", "dry"): 0,
    ("hantavirus", "rural", "rainy"): 0,
    ("hantavirus", "rural", "dry"): 0,
    ("hev_c", "urban", "rainy"): 8,
    ("hev_c", "urban", "dry"): 6,
    ("hev_c", "semi_urban", "rainy"): 0,
    ("hev_c", "semi_urban", "dry"): 0,
    ("hev_c", "rural", "rainy"): 0,
    ("hev_c", "rural", "dry"): 0,
}

# The paper's own "Overall" column, typed separately so it can disagree.
OVERALL = {("arenavirus", "rainy"): 26, ("arenavirus", "dry"): 13,
           ("hantavirus", "rainy"): 13, ("hantavirus", "dry"): 12,
           ("hev_c", "rainy"): 8, ("hev_c", "dry"): 6}
OVERALL_SCREENED = {"rainy": 336, "dry": 414}

# How each published interface maps onto the estimand's poles. `semi_urban`
# is an intermediate level and is neither pole; it is kept in the model so
# the pathogen baselines are estimated from every screened animal.
HABITAT = {"urban": "settlement", "semi_urban": "intermediate",
           "rural": "non_built"}

rows = []
for (pathogen, interface, season), n_pos in sorted(POSITIVE.items()):
    n_screened = SCREENED[(interface, season)]
    rows.append({
        "pathogen": pathogen,
        "interface": interface,
        "habitat": HABITAT[interface],
        "season": season,
        "n_positive": n_pos,
        "n_screened": n_screened,
        # Every cell here was screened, so none is unassessable. The column
        # is carried anyway: the reader of the parquet should not have to
        # know which deposit happens to have a complete panel.
        "detection": "positive" if n_pos > 0 else "negative",
        "detection_rate": n_pos / n_screened,
    })
frame = pd.DataFrame(rows)

hosts = pd.DataFrame([
    {"interface": k[0], "season": k[1], "n_screened": v}
    for k, v in sorted(SCREENED.items())
])

# --- checks against the paper's own independently printed totals ----------
# 1. Interface columns must sum to the Overall column, per pathogen, season.
for (pathogen, season), expected in sorted(OVERALL.items()):
    got = sum(v for (p, _i, s), v in POSITIVE.items()
              if p == pathogen and s == season)
    assert got == expected, (pathogen, season, got, expected)

# 2. Interface denominators must sum to the Overall denominators.
for season, expected in OVERALL_SCREENED.items():
    got = sum(v for (_i, s), v in SCREENED.items() if s == season)
    assert got == expected, (season, got, expected)

# 3. 750 rodents in all, as the abstract states.
assert sum(SCREENED.values()) == 750, sum(SCREENED.values())

# 4. Per-pathogen prevalence over all 750, as the abstract states: 5.2%
#    arenavirus, 3.3% hantavirus, 1.9% HEV-C.
for pathogen, pct in (("arenavirus", 5.2), ("hantavirus", 3.3),
                      ("hev_c", 1.9)):
    got = sum(v for (p, _i, _s), v in POSITIVE.items() if p == pathogen)
    assert abs(100.0 * got / 750 - pct) < 0.05, (pathogen, got, pct)

# 5. Any-virus rate per interface, as the abstract states: urban 14.5%,
#    semi-urban 11.9%, rural 2.1%. Semi-urban and rural carry one pathogen
#    each, so their cell sums must land exactly; urban carries three, and a
#    rodent may hold more than one, so its cell sum is an upper bound on the
#    number of infected animals and must sit at or above the stated rate.
for interface, pct in (("semi_urban", 11.9), ("rural", 2.1)):
    n = sum(v for (_p, i, _s), v in POSITIVE.items() if i == interface)
    d = sum(v for (i, _s), v in SCREENED.items() if i == interface)
    assert abs(100.0 * n / d - pct) < 0.05, (interface, n, d, pct)
urban_cells = sum(v for (_p, i, _s), v in POSITIVE.items() if i == "urban")
urban_n = sum(v for (i, _s), v in SCREENED.items() if i == "urban")
urban_infected = round(0.145 * urban_n)
assert urban_cells >= urban_infected, (urban_cells, urban_infected)
# The gap is co-infection, and the paper reports co-infected animals.
CO_INFECTIONS = urban_cells - urban_infected
assert 0 <= CO_INFECTIONS <= 10, CO_INFECTIONS

# 6. Nine screened zeros, which is the reason this deposit is usable: four
#    hantavirus, four HEV-C and one arenavirus cell were looked at and found
#    empty. Half the table is an absence that a hits-only deposit would not
#    have reported at all.
assert int((frame.n_positive == 0).sum()) == 9, int((frame.n_positive == 0).sum())

# 7. Every cell has a positive denominator; nothing is a rate without one.
assert bool((frame.n_screened > 0).all())
assert bool((frame.n_positive <= frame.n_screened).all())

if __name__ == "__main__":
    # Writes live under __main__ on purpose: tests import this module to run
    # the assertions above, and `results/` is not tracked, so an import that
    # wrote files would fail in a fresh checkout. The same lesson as the
    # Shandong transcription.
    out = Path("results/cambodia_rodent_interfaces/processed")
    out.mkdir(parents=True, exist_ok=True)
    frame.to_parquet(out / "cambodia_table1_detections.parquet", index=False)
    hosts.to_parquet(out / "cambodia_table1_screened.parquet", index=False)
    frame.to_csv(out / "cambodia_table1_detections.csv", index=False)
    print(frame.to_string(index=False))
    print(f"\n{len(frame)} cells, {int(frame.n_screened.sum())} animal-screenings, "
          f"{int(frame.n_positive.sum())} positives, "
          f"{int((frame.n_positive == 0).sum())} screened zeros")
    print(f"urban co-infections implied by the abstract: {CO_INFECTIONS}")
    print("every published total reproduced from the transcribed cells")
