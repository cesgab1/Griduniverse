"""Parse Chae+2021 Table 2 (fitted e~) and Table 3 (log e_N,env bounds) from pdftotext -layout output."""
import re, sys, pandas as pd
txt = open(sys.argv[1], encoding="utf-8").read().replace("−", "-")
name = r"([A-Z][A-Za-z0-9\-\+\. ]*?\d[A-Za-z0-9\-]*)"
t2 = {}
for m in re.finditer(r"^" + name + r"\s{2,}([A-Z])\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)-\s*(\d+\.\d+)", txt, re.M):
    t2[m.group(1).strip()] = (float(m.group(4)), float(m.group(5)), m.group(2))
t3 = {}
for m in re.finditer(name + r"\s+(-?\d+\.\d+)\s*±\s*(\d+\.\d+)\s+(-?\d+\.\d+)\s*±\s*(\d+\.\d+)", txt):
    t3[m.group(1).strip()] = tuple(float(m.group(i)) for i in (2, 3, 4, 5))
rows = [(g, *t2[g], *t3[g]) for g in t2 if g in t3]
df = pd.DataFrame(rows, columns="gal e_fit e_fit_err quality logeN_max logeN_max_err logeN_no logeN_no_err".split())
df.to_csv("data/chae2021_parsed.csv", index=False)
print(f"Table 2 rows {len(t2)}, Table 3 rows {len(t3)}, matched {len(df)}")
print(df.head(8).to_string())
