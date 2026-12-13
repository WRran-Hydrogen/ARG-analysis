"""Attach ids to PEFT-SP prediction.csv and expand probabilities.
Class order (metrics_utils.REVERSE_GLOBAL_LABEL_DICT): NO_SP, SP(Sec/SPI), LIPO(Sec/SPII), TAT(Tat/SPI), TATLIPO(Tat/SPII), PILIN(Sec/SPIII)."""
import sys, re, pandas as pd
fa, raw, out = sys.argv[1:4]
ids = [l[1:].strip().split()[0] for l in open(fa) if l.startswith(">")]
df = pd.read_csv(raw)
assert len(df) == len(ids), (len(df), len(ids))
names = ["NO_SP", "SP", "LIPO", "TAT", "TATLIPO", "PILIN"]
std = {"NO_SP": "NO_SP", "SP": "Sec/SPI", "LIPO": "Sec/SPII", "TAT": "Tat/SPI", "TATLIPO": "Tat/SPII", "PILIN": "Sec/SPIII"}
probs = df["sp_type_probabilities"].map(lambda s: [float(x) for x in re.findall(r"[-+]?\d*\.?\d+(?:e[-+]?\d+)?", s)])
res = pd.DataFrame({"seq_id": ids, "sp_type": df["sp_type_name"], "sp_type_std": df["sp_type_name"].map(std),
                    "cleavage_after_residue": df["cv_position"]})
for i, n in enumerate(names):
    res["p_" + std[n].replace("/", "_")] = probs.map(lambda v: v[i])
res.to_csv(out, sep="\t", index=False)
print(res["sp_type_std"].value_counts().to_string())
