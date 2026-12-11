"""Identify sources with few distinct potency values among eligible four-target records."""
from jak_endpoints import PROC, document_stats, load_activities, write_json

d = load_activities()
flag = document_stats(d)
mid = flag[flag.midpoints_only]
flag.to_csv(PROC / "binned_documents.csv", encoding="utf-8-sig")
summary = dict(jak_records=len(d), jak_documents=d.document_chembl_id.nunique(), flagged=len(flag),
               flagged_records=int(flag.n.sum()), midpoint_signature=len(mid), signature_records=int(mid.n.sum()),
               clean_records=int(len(d) - flag.n.sum()), clean_documents=d.document_chembl_id.nunique() - len(flag),
               peaks_nM={str(v): int(d.standard_value.eq(v).sum()) for v in (55, 550, 5500)})
write_json("binned_jak_stats.json", summary)
print(summary)
