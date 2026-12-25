"""Read-only archival sensitivity. Persist only aggregate counts."""
import csv
import gzip
import re
import sqlite3
from collections import Counter, defaultdict
from decimal import Decimal, InvalidOperation
from pathlib import Path

import sys,pandas as pd
from rebuild import token,checked
inputs,db,out=map(Path,sys.argv[1:])
TRAIN=inputs/'train_data_v1.3.1.6_publication_set_public.csv.gz'
checked(TRAIN,'2236dc960f081221bb6a6d1948b218e95db320d0113ac231f64dcff62366df8e')
checked(inputs/'meg.xlsx','0fcb76bdb06bad8c0b8177cd55f3fda78e7559ae37dfbf932f9214b429fade09')
met=inputs/'final_data_before_getting_descriptors.csv'
checked(met,'4831b2352993074baeaa85897f34e501949877c607d42d0059cb0e87a6197149')
cm=inputs/'cmsirnadb_full_raw.tsv'
checked(cm,'dfddf5c7829a036029a59e822dc4faa73cded9c8ec6aafe1a74361c43831722b')
aid=token('asset','round2/raw/cmsirnadb_full_raw_mirror.tsv')
with cm.open(encoding='utf-8-sig',newline='') as f:
 names={token('row',[aid,i]):r['The_name_of_double_helix'] for i,r in enumerate(csv.DictReader(f,delimiter='\t'),2)}
test=set(pd.read_excel(inputs/'test_88.xlsx',dtype=str,usecols=['ID']).ID)
meg=set(pd.read_excel(inputs/'meg.xlsx',dtype=str,usecols=['ID']).ID)
gmm=set(pd.read_csv(met,dtype=str,usecols=['SMDBid']).SMDBid)
INDEX=db.resolve()
SOURCES = {
    "WO2020132227A2": "WO2020132227A2",
    "WO2023003922A1": "WO2023003922A1",
    "WO2023003995A1": "WO2023003995A8",
    "WO2023049871A2": "WO2023049871A2",
}
TOL = Decimal(".00000001")


def key(target, publication, name, cell, dose, time):
    if any(x is None or not str(x).strip() for x in (target, name, cell, dose, time)):
        return None
    name = re.sub(r"(?<=\d)\.0$", "", str(name).strip().upper())
    cell = re.sub("[^a-z0-9]", "", re.sub(r" (cells|cell line)$", "", cell.lower()))
    if not cell:
        return None
    try:
        return target, publication, name, cell, Decimal(str(dose)), Decimal(str(time))
    except InvalidOperation:
        return None


right = defaultdict(list)
with sqlite3.connect(INDEX.as_uri() + "?mode=ro", uri=True) as con:
    con.execute("PRAGMA query_only=ON")
    sm={r[0] for r in con.execute("""SELECT json_extract(payload_json,'$."Seq::SMDBid"') FROM raw_records WHERE dataset_id='sirnamod_snapshot'""")}
    records = con.execute("""
        WITH sources AS (
          SELECT record_id, min(publication_number) publication
          FROM record_patents JOIN patents USING (patent_id)
          GROUP BY record_id HAVING count(DISTINCT publication_number)=1
        )
        SELECT target_normalized, publication, record_id, cell_raw,
               concentration_nM, time_h, silencing_pct
        FROM sources JOIN raw_records USING (record_id) JOIN constructs USING (record_id)
        JOIN observations USING (record_id, construct_id)
        WHERE dataset_id='cm_original_full' AND silencing_comparator='='
          AND publication IN (?,?,?,?)
    """, list(SOURCES.values()))
    for *fields, value in records:
        fields[2]=names[fields[2]]
        k = key(*fields)
        if k is not None and value is not None:
            right[k].append(Decimal(str(value)))

left = defaultdict(list)
left_all_titles = defaultdict(list)
both_units = defaultdict(list)
with gzip.open(TRAIN, "rt", newline="") as handle:
    for row in csv.DictReader(handle):
        pub = SOURCES.get(row["patent_id"].replace("-", ""))
        if not pub:
            continue
        k = key(row["gene_target_symbol_name"], pub, row["Duplex_ID"], row["cell_line_donor"],
                row["siRNA_concentration"], row["Duration_after_transfection_h"])
        if k is None or not row["mRNA_remaining_pct"]:
            continue
        value = 100 - Decimal(row["mRNA_remaining_pct"])
        left_all_titles[k].append(value)
        if re.search("PDE3B|PLIN1", row["table_title"], flags=re.I):
            continue
        left[k].append(value)
        if row["concentration_unit"].strip():
            both_units[k].append(value)


def matching_count(a, b):
    a, b = sorted(a), sorted(b)
    i = j = hits = 0
    while i < len(a) and j < len(b):
        if abs(a[i] - b[j]) < TOL:
            i += 1
            j += 1
            hits += 1
        elif a[i] < b[j]:
            i += 1
        else:
            j += 1
    return hits


results = []
for label, training in [("primary", left), ("retain_conflicting_title", left_all_titles),
                        ("require_training_dose_unit", both_units)]:
    counters = defaultdict(Counter)
    for k in training.keys() & right.keys():
        a, b = training[k], right[k]
        matches = matching_count(a, b)
        for target in (k[0], "ALL"):
            c = counters[target]
            c["shared"] += 1
            c["any_equal"] += bool(matches)
            c["max_disjoint_equal"] += matches
            if len(a) == len(b) == 1:
                c["unique"] += 1
                c["exact"] += matches
                c["exact_interior"] += bool(matches) and (0 < a[0] < 100) and (0 < b[0] < 100)
                c["within_point_one_inclusive"] += abs(a[0] - b[0]) <= Decimal(".10000001")
            elif len(set(a)) == len(set(b)) == 1:
                c["ambiguous_uniform_equal"] += bool(matches)
            elif matches:
                c["ambiguous_mixed_equal"] += 1
    for target in (*sorted({k[0] for k in left} | {k[0] for k in right}), "ALL"):
        results.append((label, target, counters[target]))

a=next(x for label,t,x in results if label=='primary' and t=='ALL')
counts=dict(meg=len(meg&test&sm),gmm=len(gmm&test&sm),**{k:a[k] for k in ['unique','exact','exact_interior','within_point_one_inclusive']})
print('Archive linkage',counts,flush=True)
# The recurrence audit of 210 duplexes is a separate, archived QC subset.
ref=pd.read_csv(Path(__file__).resolve().parents[1]/'panels/archive_counts.csv').iloc[0].to_dict()
assert all(ref[k]==v for k,v in counts.items())
pd.DataFrame([{**ref,**counts}]).to_csv(out,index=False)
