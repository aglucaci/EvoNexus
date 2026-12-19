"""Table 1 of Sun et al. 2024, transcribed as a three-state stratum table.

The deposit is a published table, not a sequencing archive, so there is no
builder for it. The point of transcribing it here is that the authors wrote
down all three states this project needs: a positive count, a denominator of
animals actually screened, and -- for F. tularensis in 'Other habitats' -- an
explicit "no testing was conducted", which is `unassessable` rather than zero.

Source: China CDC Weekly 6(36):911-917, Table 1, page 913.
DOI 10.46234/ccdcw2024.193. Licence CC BY-NC.
sha256 of the PDF transcribed: 7f051395f54610c83e0f06e4220c0693d128e4946292a4d1a5e5ef509f5e20bd
"""
from pathlib import Path

import pandas as pd

HABITATS = ["Rural residential areas", "Urban residential areas",
            "Key industries", "Other habitats"]

# Sieve's own habitat vocabulary. 'Other habitats' is farmland + forestland
# reported as one bucket, so agricultural and wild are NOT separable here --
# the same way Xiang's mixed pools lose the Field arm. It is mapped to
# `non_built` and must not be read as either pole on its own.
SIEVE_HABITAT = {
    "Rural residential areas": "settlement",
    "Urban residential areas": "settlement",
    "Key industries": "industrial",
    "Other habitats": "non_built",
}

# pathogen: (screened per habitat, positive per habitat); None = not tested
TABLE1 = {
    "Hantavirus":                 ([1305, 90, 959, 394], [29, 0, 4, 38]),
    "Dabie bandavirus":           ([1323, 90, 962, 394], [0, 0, 0, 0]),
    "Leptospira interrogans":     ([1226, 88, 959, 374], [15, 0, 12, 2]),
    "Rickettsia typhi":           ([412, 32, 489, 29],   [8, 0, 1, 0]),
    "Orientia tsutsugamushi":     ([501, 20, 474, 47],   [0, 0, 0, 0]),
    "Anaplasma phagocytophilum":  ([276, 2, 339, 7],     [0, 0, 1, 0]),
    # the published cell is "-", meaning no testing: unassessable, not zero.
    "Francisella tularensis":     ([241, 2, 271, 6],     [1, 0, 0, None]),
}

RODENTS = {  # captures per habitat, for the denominator context
    "Rattus norvegicus": [986, 525, 561, 47],
    "Rattus flavipectus": [17, 6, 11, 0],
    "Mus musculus": [835, 448, 340, 2],
    "Apodemus agrarius": [128, 9, 70, 7],
    "Others": [81, 26, 46, 0],
}

rows = []
for pathogen, (screened, positive) in TABLE1.items():
    for h, n, k in zip(HABITATS, screened, positive):
        rows.append({
            "dataset": "shandong_vector_surveillance",
            "pathogen": pathogen,
            "habitat_published": h,
            "habitat": SIEVE_HABITAT[h],
            "n_screened": n,
            "n_positive": k,
            "detection": ("unassessable" if k is None
                          else "positive" if k > 0 else "negative"),
        })
frame = pd.DataFrame(rows)

# Published totals are the arithmetic check: if the transcription is wrong the
# row sums will not reproduce the paper's own Total column.
TOTALS = {"Hantavirus": (2748, 71), "Dabie bandavirus": (2769, 0),
          "Leptospira interrogans": (2647, 29), "Rickettsia typhi": (962, 9),
          "Orientia tsutsugamushi": (1042, 0),
          "Anaplasma phagocytophilum": (624, 1),
          "Francisella tularensis": (520, 1)}
for pathogen, (tot_n, tot_k) in TOTALS.items():
    sub = frame[frame.pathogen == pathogen]
    got_n = int(sub.n_screened.sum())
    got_k = int(sub.n_positive.fillna(0).sum())
    assert got_n == tot_n, (pathogen, "screened", got_n, tot_n)
    assert got_k == tot_k, (pathogen, "positive", got_k, tot_k)

hosts = pd.DataFrame(
    [{"host_species": s, "habitat_published": h, "habitat": SIEVE_HABITAT[h],
      "n_captured": n}
     for s, counts in RODENTS.items() for h, n in zip(HABITATS, counts)])
tot = hosts.groupby("habitat_published").n_captured.sum().to_dict()
assert [tot[h] for h in HABITATS] == [2047, 1014, 1028, 56], tot

# Everything above is arithmetic on constants, so importing this module is
# the check and nothing else. The writes are deliberately under __main__:
# tests/test_screening.py imports the module to run the assertions, and an
# import that writes files needs `results/` to already exist -- which it does
# not in a fresh checkout, because `results/` is not tracked. That made the
# test pass locally and fail on CI.
if __name__ == "__main__":
    out = Path("results/shandong_vector_surveillance/processed")
    out.mkdir(parents=True, exist_ok=True)
    frame.to_parquet(out / "shandong_table1_detections.parquet", index=False)
    hosts.to_parquet(out / "shandong_table1_hosts.parquet", index=False)
    frame.to_csv(out / "shandong_table1_detections.csv", index=False)
    print(frame.to_string(index=False))
    print("\nevery published total reproduced from the transcribed cells")
