"""Export the lineage motif candidates used in Figure 5."""
from pathlib import Path
import pandas as pd

root = Path(__file__).resolve().parents[1]
rows = pd.read_csv(root / "data/Table_S4_candidates.tsv", sep="\t")
columns = ["population", "motif", "TF_gene", "effect_screen", "FDR", "screen"]
rows[columns].to_excel(root / "Table_S4_motif_candidates.xlsx", index=False,
                       sheet_name="Motif candidates")
