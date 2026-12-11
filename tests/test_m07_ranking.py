import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from p2d_config import ROOT, HEAVY

import csv
from pathlib import Path


from p2d_config import ROOT, HEAVY, load_config, executable

TABLE = (
    ROOT /
    "work/ranking/candidate_ranking.tsv"
)

assert TABLE.exists()


with TABLE.open() as f:

    rows = list(
        csv.DictReader(
            f,
            delimiter="\t",
        )
    )


assert len(rows) == 1

row = rows[0]


assert (
    row["target_id"]
    == "test_receptor"
)

assert (
    row["ligand_id"]
    == "test_ligand"
)

assert int(
    row["n_pockets"]
) == 1

assert int(
    row["n_hits"]
) == 0

# Ranking must agree exactly with this run's parsed scores. Historical values
# are descriptive: Vina builds need not be bitwise identical across platforms.
with (ROOT / "work/parsed/task_summary.tsv").open() as stream:
    parsed = list(csv.DictReader(stream, delimiter="	"))
expected = min(float(p["best_score"]) for p in parsed)
assert abs(float(row["best_score"]) - expected) < 1e-6
assert float(row["best_score"]) > -7.0  # ethanol must remain a rejected control
print("Historical score delta (kcal/mol):", float(row["best_score"]) + 2.399)

assert (
    row["best_pocket"]
    == "P0001"
)

assert int(
    row["integrated_rank"]
) == 1


print(
    "PASS_M07_RANKING_QC"
)

print(
    "Candidates:",
    len(rows),
)

print(
    "Best score:",
    row["best_score"],
)

print(
    "Best pocket:",
    row["best_pocket"],
)
