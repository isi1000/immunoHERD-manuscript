#!/usr/bin/env python3
"""Table 5: the panel of antigens from licensed or commercial vaccines.

The final model scores 23 established protective immunogens as a positive
control. Table 5 names them but carries no accessions, so the scores are matched
to the deposited predictions by host and rank, which is unambiguous.

Writes output/table5_vaccine_panel.csv.
"""

import csv
import sys

from _data import CORE, Table, done, load, out

THR = 0.5


def main() -> int:
    p = load("benchmark", "panel_vacunas_predicciones.csv")

    c = Table("Table 5 — the 23 scores, by host and rank")
    for host, d in p.groupby("host"):
        for i, v in enumerate(sorted(d.score, reverse=True), 1):
            c.add(f"{host} #{i}", v)

    rec = (p.score >= THR)
    claims = Table("Results — what the panel recovers")
    claims.add("antigens", len(p))
    claims.add("recovered", int(rec.sum()))
    claims.add("recovered, %", 100 * rec.mean())
    claims.add("mean score", p.score.mean())

    print("per-host recovery")
    rows = []
    for host in CORE:
        d = p[p.host == host]
        if d.empty:
            continue
        n_rec = int((d.score >= THR).sum())
        print(f"  {host:<16} {n_rec}/{len(d)}   mean {d.score.mean():.3f}")
        for _, x in d.sort_values("score", ascending=False).iterrows():
            rows.append({"host": host, "id": x.id, "score": f"{x.score:.3f}",
                         "recovered": int(x.score >= THR)})

    # the two the model misses are worth naming: they are the cases to discuss
    missed = p[p.score < THR].sort_values("score")
    print(f"\nnot recovered at {THR}: " +
          ", ".join(f"{x.id} ({x.score:.3f})" for _, x in missed.iterrows()))
    with (out("table5_vaccine_panel.csv")).open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    return done(c, claims)


if __name__ == "__main__":
    sys.exit(main())
