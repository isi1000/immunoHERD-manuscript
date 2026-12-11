#!/usr/bin/env python3
"""Apply the source domains that the taxid lookup could not resolve.

The lookup behind source_organism_domain.tsv failed on 1,242 records. Their
names are strain-level or doubled up ("SARS-CoV1", which is 177 records on its
own, "Newcastle disease virus (strain La Sota)", "Chlamydia pecorum | Chlamydia
pecorum E58"), so the NCBI dump does not match them literally and they carry no
superkingdom. Left that way they fall outside the three domains of Figure 1d.

The assignments live in data/taxonomy/domain_assignments.tsv, one row per
organism, not in this script: read it to see what every record was given and on
what grounds, and edit it to change one. decided_by records the grounds:

  resolved_by_genus   the genus the resolved rows of the file agree on
  resolved_by_name    the organism's first word is such a genus
  resolved_as_virus   the name carries virus, phage or a known virus acronym
  named_virus         the name is a named virus read one by one, where the
                      family is inside a single word: Human alphaherpesvirus 1,
                      Measles morbillivirus, ZIKV/H. sapiens/Brazil/SPH/2015
  unresolved          none applied; the record keeps no domain. What is left is
                      124 records with no organism name, two synthetic
                      constructs and two plasmids, which Table S1 also leaves
                      outside the three domains

Running this is idempotent: it writes the same domains again.

    python3 pipeline/10_complete_source_domains.py
"""
import sys
from pathlib import Path

import pandas as pd

TAX = Path(__file__).resolve().parents[1] / "data" / "taxonomy"
TABLE = TAX / "source_organism_domain.tsv"
ASSIGNED = TAX / "domain_assignments.tsv"


def main() -> int:
    if not ASSIGNED.exists():
        print(f"{ASSIGNED.name} is missing; nothing to apply")
        return 1

    d = pd.read_csv(TABLE, sep="\t")
    a = pd.read_csv(ASSIGNED, sep="\t")

    # an organism can appear twice, once with its genus and once without, and
    # the two go to different domains, so the genus is part of the key
    def key(frame):
        return list(zip(frame.organism.fillna("\0"),
                        frame.genus_original.fillna("\0")))

    dom = dict(zip(key(a), a.domain_group))
    how = dict(zip(key(a), a.decided_by))

    k = pd.Series(key(d), index=d.index)
    touch = k.isin(dom) & (
        (d.domain_group == "Unassigned") | d.review_flag.isin(
            ["resolved_by_genus", "resolved_by_name", "resolved_as_virus"]))
    n = int(touch.sum())
    d.loc[touch, "domain_group"] = k[touch].map(dom)
    d.loc[touch, "review_flag"] = k[touch].map(how).replace(
        {"unresolved": "unresolved_taxid"})

    d.to_csv(TABLE, sep="\t", index=False)

    print(f"{len(a):,} organisms in {ASSIGNED.name}, {n:,} records set\n")
    for k, sub in a.groupby("decided_by"):
        print(f"  {k:<22}{len(sub):>5} organisms{int(sub.records.sum()):>8} records")
    print()
    for k, sub in d.groupby("domain_group"):
        print(f"  {k:<22}{len(sub):>6} records in all")
    return 0


if __name__ == "__main__":
    sys.exit(main())
