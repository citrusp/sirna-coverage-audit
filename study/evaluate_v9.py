"""Archived evaluation of two fixed cohorts. Exports aggregate scores only."""
import argparse
import csv
import hashlib
import json
import platform
import re
import sqlite3
import time
import zipfile
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.stats import rankdata

OUT = Path(".").resolve()
A = Path("en_splits")
DB = Path("sirna_atlas_v0.3.sqlite")
LINK = Path("matched_clauses.tsv")
REF_INFLATION_DIR = None
EXPECTED_DB_SHA = "fbcfa451e24f2c884a932e9016566b78ebaf286e0185526037693e4a0e75d6a5"
VERIFY_DB_SHA = True
SEED = 20261215
BOOT_SEED = 20261216

MODELS = [
    "Mean_Null",
    "Source_Mean",
    "Ridge_SeqOnly",
    "Ridge_SeqMod",
    "RBF_KRR_SeqMod",
    "Sim_kNN_SeqMod",
]

BASES = ["A", "C", "G", "U"]
BASE_IDX = {b: i for i, b in enumerate(BASES)}
DINUCS = [a + b for a in BASES for b in BASES]
DINUC_IDX = {d: i for i, d in enumerate(DINUCS)}

CM_MOD_CATS = [
    "2-O-methylribose",
    "2-fluororibose",
    "2-deoxyribose",
    "locked nucleic acid",
    "hexitol nucleic acid",
    "unlocked nucleic acid",
    "ps",
]
CM_MOD_IDX = {m: i for i, m in enumerate(CM_MOD_CATS)}


HASHES = {'sirna_atlas_v0.3.sqlite': 'fbcfa451e24f2c884a932e9016566b78ebaf286e0185526037693e4a0e75d6a5', 'matched_clauses.tsv': '3f2c1cbee3807a132d79a7649399c28e0517e60e2686eb77261b1bec22a03ac5', 'en_files.csv': '9028b3506792d28126b01b2659fd77fb82459a403f32b4710800de09d4fd3015', 'test_88.xlsx': '9a9cd713ead6ef728b4d0ec5a910c86b25a5b500c0670879e7a2e4aca5c438b2', 'train_88_1.xlsx': 'd8456fad29d317b84173fc7ae427f534e4b9898098ae4ec9e19260559f610ee8', 'train_88_2.xlsx': '34714fb29444602850269fe75dbbcd62474d7dfe8ed8d38c20a0671552bb41e2', 'train_88_3.xlsx': '9a52a9eac50443191ba59d714c52297e74d9ab31c114eff66ac8362b1d6f913f', 'train_88_4.xlsx': '5dac1ce567f22395ff70aaf705ea7ce5333cabfc38144f8e94c678895e6e0666', 'train_88_5.xlsx': '726d3b36e8ca2a2ab1a719d73c5f8faa199295f7ae3a976a5da0c2f42a45fc7d', 'valid_88_1.xlsx': '0a1736e744f307d4c8ed19413081cc227bc2c74c6db705526805577cae5cedae', 'valid_88_2.xlsx': '0943a5cbf45db0e4cf971ba4330ae9cd03c057ea603dc2289efa2878cbcebbf2', 'valid_88_3.xlsx': '8786c9d712a0f9be26e6b0c94a78681ed18e0f073bd4aefc4a5b91721bd3b359', 'valid_88_4.xlsx': 'c8eb045322f53a31b0190f5286a7eaa676708e0e959c1c55133dcc2ce47bf1f6', 'valid_88_5.xlsx': 'a343bb67f5970dba17d35fca34602d56786de0e0bd5a778d26bbffce63d25da0'}

def input_key(f):
    if f == DB:
        return "database/sirna_atlas_v0.3.sqlite"
    if f == LINK:
        return "discovery_20261214/round11/links/supplement/matched_clauses.tsv"
    return "discovery_20261214/round11/review/" + f.name


def sha(f: Path) -> str:
    with f.open("rb") as h:
        return hashlib.file_digest(h, "sha256").hexdigest()


def connect():
    assert __debug__ and not DB.is_symlink()
    assert not any(Path(str(DB) + s).exists() for s in ("-wal", "-journal"))
    if VERIFY_DB_SHA and EXPECTED_DB_SHA:
        assert sha(DB) == EXPECTED_DB_SHA, f"DB SHA mismatch: {sha(DB)}"
    c = sqlite3.connect(DB.as_uri() + "?mode=ro&immutable=1", uri=True)
    c.execute("PRAGMA query_only=ON")
    assert c.execute("PRAGMA query_only").fetchone() == (1,)
    return c


def parse_mod_pairs(mod_str: str, pos_str: str):
    if not mod_str or not pos_str:
        return []
    m_parts = [p.strip().lower() for p in mod_str.split("*") if p.strip()]
    p_parts = [p.strip() for p in pos_str.split("*") if p.strip()]
    out = []
    for m, p_chunk in zip(m_parts, p_parts):
        m_norm = re.sub(r"\s+", " ", m)
        for tok in re.split(r"[,;\s]+", p_chunk):
            if tok.isdigit():
                out.append((m_norm, int(tok)))
    return out


def canonical_en_mod(m: str) -> str:
    if not m:
        return "other"
    if "2-o-methyl" in m or "2'-o-methyl" in m or "2-ome" in m:
        return "2-ome"
    if "fluoro" in m:
        return "2-f"
    if "phosphorothioate" in m:
        return "ps"
    if "unlocked" in m:
        return "una"
    if "locked" in m or "lna" in m:
        if "amino" in m or "oxetane" in m or "adamant" in m or "pyren" in m:
            return "lna_deriv"
        return "lna"
    if "deoxy" in m or "dna" in m:
        return "dna"
    if "hexitol" in m or "hna" in m:
        return "hna"
    if "aminoethyl" in m:
        return "aminoethyl"
    if "aminopropoxymethyl" in m:
        return "aminopropoxymethyl"
    if "morpholino" in m:
        return "morpholino"
    return m


def sheet(name: str) -> pd.DataFrame:
    f = A / (name + ".xlsx")
    assert sha(f) == next(
        x["sha256"]
        for x in csv.DictReader((A / "en_files.csv").open())
        if Path(x["file"]).name == f.name
    )
    with zipfile.ZipFile(f) as z:
        ss = (
            ["".join(x.itertext()) for x in ET.fromstring(z.read("xl/sharedStrings.xml"))]
            if "xl/sharedStrings.xml" in z.namelist()
            else []
        )
        data = []
        for row in ET.fromstring(z.read("xl/worksheets/sheet1.xml")).find("{*}sheetData"):
            rec = {}
            for x in row:
                col = x.get("r").rstrip("0123456789")
                if name == "test_88" and len(col) == 1:
                    col = chr(ord(col) - 1)
                if col not in "ADEFGHIJ":
                    continue
                val = x.findtext("{*}v", "")
                if x.get("t") == "s":
                    val = ss[int(val)]
                if x.get("t") == "inlineStr":
                    val = "".join(x.itertext())
                rec[col] = (
                    "".join(val.split()).upper().replace("T", "U")
                    if col in ("D", "G")
                    else val.strip()
                )
            if not data:
                assert rec["A"] == "ID" and rec["J"] == "PCT"
                data.append(None)
                continue

            def fp(cols):
                return hashlib.sha256(json.dumps([rec.get(k, "") for k in cols]).encode()).hexdigest()

            s_mods = [(canonical_en_mod(m), pos) for m, pos in parse_mod_pairs(rec.get("E", ""), rec.get("F", ""))]
            a_mods = [(canonical_en_mod(m), pos) for m, pos in parse_mod_pairs(rec.get("H", ""), rec.get("I", ""))]
            data.append((rec["A"], rec.get("J", ""), bool(rec.get("D") and rec.get("G")), fp("DG"), fp("EFHI"), rec.get("D", ""), rec.get("G", ""), s_mods, a_mods))
    return pd.DataFrame(data[1:], columns=["id", "y", "strands", "raw_group", "form", "sense_seq", "anti_seq", "sense_mods", "anti_mods"])


def load_en():
    c = connect()
    refs = pd.read_sql_query(
        """select json_extract(payload_json,'$."Seq::SMDBid"') id,
                  json_extract(payload_json,'$."Seq::Reference"') ref,
                  bare_duplex_key duplex
           from raw_records join constructs using(record_id)
           where dataset_id='sirnamod_snapshot'""",
        c,
    ).set_index("id")
    c.close()
    assert refs.index.is_unique and len(refs) == 4894

    def get(k):
        t = sheet(k).join(refs, on="id")
        t["y"] = pd.to_numeric(t.y, errors="coerce")
        return t

    return get("test_88"), [(get(f"train_88_{i}"), get(f"valid_88_{i}")) for i in range(1, 6)]


def partitions(t: pd.DataFrame, key: str) -> np.ndarray:
    assert t[key].notna().all()
    groups = t.groupby(key, sort=True).size()
    rng = np.random.default_rng(SEED)
    names = groups.index.to_numpy()[rng.permutation(len(groups))]
    if key == "target":
        return t[key].map({g: i for i, g in enumerate(sorted(names))}).to_numpy()
    bins = np.zeros(5, int)
    lookup = {}
    for g in sorted(names, key=lambda g: -groups[g]):
        j = int(bins.argmin())
        lookup[g] = j
        bins[j] += groups[g]
    assert bins.min() > 0
    return t[key].map(lookup).to_numpy()


def inner_group_folds(groups: np.ndarray, n_splits: int = 3, seed: int = SEED) -> np.ndarray:
    uniq = pd.Series(groups).value_counts()
    rng = np.random.default_rng(seed)
    names = uniq.index.to_numpy()[rng.permutation(len(uniq))]
    actual_k = min(n_splits, len(names))
    if actual_k < 2:
        return np.arange(len(groups)) % 2
    bins = np.zeros(actual_k, int)
    lookup = {}
    for g in sorted(names, key=lambda g: -uniq[g]):
        j = int(bins.argmin())
        lookup[g] = j
        bins[j] += uniq[g]
    return np.array([lookup[g] for g in groups], dtype=int)


def encode_sequence_features(df: pd.DataFrame, max_len: int = 21) -> np.ndarray:
    n = len(df)
    dim = 2 * max_len * 5 + 2 + 6 + 32
    X = np.zeros((n, dim), dtype=np.float64)
    s_list = df["sense_seq"].tolist()
    a_list = df["anti_seq"].tolist()
    for i in range(n):
        s_seq = s_list[i] or ""
        a_seq = a_list[i] or ""
        for p, ch in enumerate(s_seq[:max_len]):
            X[i, p * 5 + BASE_IDX.get(ch, 4)] = 1.0
        off = max_len * 5
        for p, ch in enumerate(a_seq[:max_len]):
            X[i, off + p * 5 + BASE_IDX.get(ch, 4)] = 1.0
        off2 = 2 * max_len * 5
        sl, al = max(len(s_seq), 1), max(len(a_seq), 1)
        X[i, off2], X[i, off2 + 1] = len(s_seq), len(a_seq)
        s_gc = sum(1 for c in s_seq if c in ("G", "C")) / sl
        a_gc = sum(1 for c in a_seq if c in ("G", "C")) / al
        a_5p = sum(1 for c in a_seq[:4] if c in ("G", "C")) / max(len(a_seq[:4]), 1)
        a_3p = sum(1 for c in a_seq[15:19] if c in ("G", "C")) / max(len(a_seq[15:19]), 1)
        a_seed = sum(1 for c in a_seq[1:8] if c in ("G", "C")) / max(len(a_seq[1:8]), 1)
        X[i, off2 + 2 : off2 + 8] = [s_gc, a_gc, a_5p, a_3p, a_5p - a_3p, a_seed]
        off3 = off2 + 8
        if len(a_seq) >= 2:
            inv = 1.0 / (len(a_seq) - 1)
            for p in range(len(a_seq) - 1):
                di = DINUC_IDX.get(a_seq[p : p + 2])
                if di is not None:
                    X[i, off3 + di] += inv
        off4 = off3 + 16
        if len(s_seq) >= 2:
            inv = 1.0 / (len(s_seq) - 1)
            for p in range(len(s_seq) - 1):
                di = DINUC_IDX.get(s_seq[p : p + 2])
                if di is not None:
                    X[i, off4 + di] += inv
    return X


def build_mod_vocab(train_df: pd.DataFrame, max_cats: int = 12):
    cnt = Counter()
    for mods in train_df["sense_mods"]:
        for m, _ in mods:
            cnt[m] += 1
    for mods in train_df["anti_mods"]:
        for m, _ in mods:
            cnt[m] += 1
    return [m for m, _ in cnt.most_common(max_cats)]


def encode_en_mod_features(df: pd.DataFrame, vocab: list, max_pos: int = 23) -> np.ndarray:
    vmap = {m: idx for idx, m in enumerate(vocab)}
    k = len(vocab) + 1
    n = len(df)
    pos_dim = 2 * max_pos * k
    reg_dim = 2 * 4 * k
    X = np.zeros((n, pos_dim + reg_dim + 4), dtype=np.float64)
    s_mods_list, a_mods_list = df["sense_mods"].tolist(), df["anti_mods"].tolist()
    s_seqs, a_seqs = df["sense_seq"].tolist(), df["anti_seq"].tolist()
    for i in range(n):
        for s_idx, (mods, seq) in enumerate([(s_mods_list[i], s_seqs[i]), (a_mods_list[i], a_seqs[i])]):
            p_base = s_idx * max_pos * k
            r_base = pos_dim + s_idx * 4 * k
            seen_pos = set()
            for m, pos in mods:
                c_idx = vmap.get(m, k - 1)
                if 1 <= pos <= max_pos:
                    X[i, p_base + (pos - 1) * k + c_idx] = 1.0
                seen_pos.add(pos)
                if 1 <= pos <= 4:
                    X[i, r_base + 0 * k + c_idx] += 1.0
                if 2 <= pos <= 8:
                    X[i, r_base + 1 * k + c_idx] += 1.0
                if 9 <= pos <= 15:
                    X[i, r_base + 2 * k + c_idx] += 1.0
                if pos >= 16:
                    X[i, r_base + 3 * k + c_idx] += 1.0
            X[i, pos_dim + reg_dim + s_idx] = len(seen_pos)
            X[i, pos_dim + reg_dim + 2 + s_idx] = len(seen_pos) / max(len(seq or ""), 1)
    return X


def encode_cm_mod_matrix(df: pd.DataFrame, conn, max_pos: int = 23) -> np.ndarray:
    n = len(df)
    cid_to_row = {str(c): i for i, c in enumerate(df["construct_id"].to_numpy())}
    k = len(CM_MOD_CATS)
    pos_dim = 2 * max_pos * k
    reg_dim = 2 * 4 * k
    X = np.zeros((n, pos_dim + reg_dim + 4), dtype=np.float64)
    sql = """
    SELECT ma.construct_id, s.role, ma.position_1based, ma.canonical_sugar, ma.explicit_linkage
    FROM modification_annotations ma
    JOIN strands s ON ma.strand_id = s.strand_id
    JOIN constructs co ON ma.construct_id = co.construct_id
    JOIN raw_records rr ON co.record_id = rr.record_id
    WHERE rr.dataset_id = 'cm_original_full'
      AND s.role IN ('sense', 'antisense')
      AND ma.position_1based IS NOT NULL
    """
    seen_pos = [set() for _ in range(n * 2)]
    for cid, role, pos, sugar, link in conn.cursor().execute(sql):
        row = cid_to_row.get(cid)
        if row is None:
            continue
        s_idx = 0 if role == "sense" else 1
        p_base = s_idx * max_pos * k
        r_base = pos_dim + s_idx * 4 * k
        pos = int(pos)
        cats = []
        if sugar in CM_MOD_IDX:
            cats.append(CM_MOD_IDX[sugar])
        if link and "phosphorothioate" in link:
            cats.append(CM_MOD_IDX["ps"])
        if not cats:
            continue
        seen_pos[row * 2 + s_idx].add(pos)
        for c_idx in cats:
            if 1 <= pos <= max_pos:
                X[row, p_base + (pos - 1) * k + c_idx] = 1.0
            if 1 <= pos <= 4:
                X[row, r_base + 0 * k + c_idx] += 1.0
            if 2 <= pos <= 8:
                X[row, r_base + 1 * k + c_idx] += 1.0
            if 9 <= pos <= 15:
                X[row, r_base + 2 * k + c_idx] += 1.0
            if pos >= 16:
                X[row, r_base + 3 * k + c_idx] += 1.0
    s_lens = df["sense_seq"].str.len().fillna(1).clip(lower=1).to_numpy()
    a_lens = df["anti_seq"].str.len().fillna(1).clip(lower=1).to_numpy()
    for i in range(n):
        sc, ac = len(seen_pos[i * 2]), len(seen_pos[i * 2 + 1])
        X[i, pos_dim + reg_dim + 0] = sc
        X[i, pos_dim + reg_dim + 1] = ac
        X[i, pos_dim + reg_dim + 2] = sc / s_lens[i]
        X[i, pos_dim + reg_dim + 3] = ac / a_lens[i]
    return X


def encode_cm_conditions(u: pd.DataFrame, b: pd.DataFrame):
    u_dose = u["dose"].to_numpy(dtype=float)
    b_dose = b["dose"].to_numpy(dtype=float)
    pos_u = u_dose[np.isfinite(u_dose) & (u_dose > 0)]
    med_ld = float(np.median(np.log10(pos_u))) if len(pos_u) else 0.0
    u_ld = np.where(np.isfinite(u_dose) & (u_dose > 0), np.log10(np.maximum(u_dose, 1e-12)), med_ld)
    b_ld = np.where(np.isfinite(b_dose) & (b_dose > 0), np.log10(np.maximum(b_dose, 1e-12)), med_ld)
    u_dm = (~(np.isfinite(u_dose) & (u_dose > 0))).astype(float)
    b_dm = (~(np.isfinite(b_dose) & (b_dose > 0))).astype(float)

    u_tm, b_tm = u["tm"].to_numpy(dtype=float), b["tm"].to_numpy(dtype=float)
    fin_tm = u_tm[np.isfinite(u_tm)]
    med_tm = float(np.median(fin_tm)) if len(fin_tm) else 24.0
    u_t = np.where(np.isfinite(u_tm), u_tm, med_tm)
    b_t = np.where(np.isfinite(b_tm), b_tm, med_tm)
    u_tmiss, b_tmiss = (~np.isfinite(u_tm)).astype(float), (~np.isfinite(b_tm)).astype(float)

    top_cells = [c for c, _ in Counter(u["cell"].fillna("")).most_common(15) if c]
    cmap = {c: i for i, c in enumerate(top_cells)}
    nc = len(top_cells) + 1
    U_c = np.zeros((len(u), nc), dtype=np.float64)
    B_c = np.zeros((len(b), nc), dtype=np.float64)
    for i, cv in enumerate(u["cell"].fillna("")):
        U_c[i, cmap.get(cv, nc - 1)] = 1.0
    for i, cv in enumerate(b["cell"].fillna("")):
        B_c[i, cmap.get(cv, nc - 1)] = 1.0
    return np.column_stack([u_ld, u_dm, u_t, u_tmiss, U_c]), np.column_stack([b_ld, b_dm, b_t, b_tmiss, B_c])


def standardize_fit_transform(X_tr: np.ndarray, X_te: np.ndarray):
    mu = X_tr.mean(axis=0)
    sd = X_tr.std(axis=0)
    active = sd > 1e-10
    return (X_tr[:, active] - mu[active]) / sd[active], (X_te[:, active] - mu[active]) / sd[active]


def fit_predict_ridge(X_tr, y_tr, X_te, lam: float) -> np.ndarray:
    y_mu = float(np.mean(y_tr))
    yc = y_tr - y_mu
    n, d = X_tr.shape
    if n >= d:
        A_mat = X_tr.T @ X_tr
        A_mat[np.diag_indices(d)] += lam
        w = np.linalg.solve(A_mat, X_tr.T @ yc)
        return y_mu + X_te @ w
    G_mat = X_tr @ X_tr.T
    G_mat[np.diag_indices(n)] += lam
    alpha = np.linalg.solve(G_mat, yc)
    return y_mu + (X_te @ X_tr.T) @ alpha


def scale_distance(X):
    # Direct coordinate differences give exact zeros for identical vectors.
    # Each off-diagonal distance occurs twice in the old square matrix.
    from scipy.spatial.distance import pdist
    dist = pdist(X, metric="sqeuclidean")
    positive = dist[dist > 0]
    return float(np.median(positive)) if positive.size else float(X.shape[1])


def neighbors(S, k):
    # Quantized cosine, then original training position. Resolve the entire
    # boundary tie, not just the arbitrary subset retained by argpartition.
    np.round(S, 9, out=S)
    idx = np.argpartition(-S, k-1, axis=1)[:, :k].copy()
    edge = np.take_along_axis(S, idx[:, -1:], axis=1)
    vals = np.take_along_axis(S, idx, axis=1)
    for i in np.flatnonzero((S == edge).sum(1) > (vals == edge).sum(1)):
        better = idx[i, vals[i] > edge[i, 0]]
        tie = np.flatnonzero(S[i] == edge[i, 0])
        idx[i] = np.r_[better, tie[:k-len(better)]]
    vals = np.take_along_axis(S, idx, axis=1)
    return np.take_along_axis(idx, np.lexsort((idx, -vals), axis=1), axis=1)


def sq_dists(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    a2 = np.sum(A * A, axis=1, keepdims=True)
    b2 = np.sum(B * B, axis=1, keepdims=True).T
    return np.maximum(a2 + b2 - 2.0 * (A @ B.T), 0.0)


# -------------------- STRICT ZERO-INNER-LEAKAGE EN MODELS --------------------
def fit_en_strict(u: pd.DataFrame, b: pd.DataFrame, X_seq_tr: np.ndarray, X_seq_te: np.ndarray, key: str):
    """Every inner CV fold independently fits mod vocab & z-score standardization."""
    inner_key = key if key in u.columns and u[key].notna().all() else "id"
    fids = inner_group_folds(u[inner_key].to_numpy(), n_splits=3, seed=SEED + 1)
    uniq_f = np.unique(fids)
    y_tr = u.y.to_numpy(dtype=float)

    lams_r = (1.0, 10.0, 100.0, 1000.0, 10000.0)
    gamma_mults = (0.25, 1.0, 4.0)
    lams_k = (0.05, 0.25, 1.0, 5.0)
    ks_knn = (3, 5, 10, 20)

    # Pre-build inner fold preprocessed matrices strictly inside each inner training split
    err_rseq = {lam: 0.0 for lam in lams_r}
    err_rsm = {lam: 0.0 for lam in lams_r}
    err_krr = {(gm, lam): 0.0 for gm in gamma_mults for lam in lams_k}
    err_knn = {k: 0.0 for k in ks_knn}
    n_inner_tot = 0

    for f in uniq_f:
        itr = np.flatnonzero(fids != f)
        iva = np.flatnonzero(fids == f)
        u_in, v_in = u.iloc[itr], u.iloc[iva]
        y_in, y_va = y_tr[itr], y_tr[iva]
        n_inner_tot += len(iva)

        # Seq-only strict inner standardization
        Xs_tr, Xs_va = standardize_fit_transform(X_seq_tr[itr], X_seq_tr[iva])
        for lam in lams_r:
            err_rseq[lam] += float(np.sum(np.abs(y_va - fit_predict_ridge(Xs_tr, y_in, Xs_va, lam))))

        # Seq+Mod strict inner vocab + inner standardization
        voc_in = build_mod_vocab(u_in, max_cats=12)
        Xm_tr = np.hstack([X_seq_tr[itr], encode_en_mod_features(u_in, voc_in)])
        Xm_va = np.hstack([X_seq_tr[iva], encode_en_mod_features(v_in, voc_in)])
        Xsm_tr, Xsm_va = standardize_fit_transform(Xm_tr, Xm_va)

        for lam in lams_r:
            err_rsm[lam] += float(np.sum(np.abs(y_va - fit_predict_ridge(Xsm_tr, y_in, Xsm_va, lam))))

        # Exact RBF KRR on inner-standardized features
        rng = np.random.default_rng(SEED + 2 + int(f))
        sidx = rng.choice(len(Xsm_tr), size=min(len(Xsm_tr), 350), replace=False)
        med_d2 = scale_distance(Xsm_tr[sidx])
        D2_tt = sq_dists(Xsm_tr, Xsm_tr)
        D2_vt = sq_dists(Xsm_va, Xsm_tr)
        y_mu_in = float(np.mean(y_in))
        yc_in = y_in - y_mu_in
        for gm in gamma_mults:
            g = gm / med_d2
            K_tt_base = np.exp(-g * D2_tt)
            K_vt = np.exp(-g * D2_vt)
            for lam in lams_k:
                K_tt = K_tt_base.copy()
                K_tt[np.diag_indices(len(Xsm_tr))] += lam
                alpha = np.linalg.solve(K_tt, yc_in)
                pred = y_mu_in + K_vt @ alpha
                err_krr[(gm, lam)] += float(np.sum(np.abs(y_va - pred)))

        # Cosine kNN on inner-standardized features
        U_tr = Xsm_tr / np.maximum(np.linalg.norm(Xsm_tr, axis=1, keepdims=True), 1e-12)
        U_va = Xsm_va / np.maximum(np.linalg.norm(Xsm_va, axis=1, keepdims=True), 1e-12)
        S_vt = U_va @ U_tr.T
        for k in ks_knn:
            ke = min(k, S_vt.shape[1])
            idx = neighbors(S_vt, ke)
            vals = np.take_along_axis(S_vt, idx, axis=1)
            w = np.maximum(vals, 0.0) ** 2
            ws = w.sum(axis=1)
            pred = np.where(ws > 1e-12, (w * y_in[idx]).sum(axis=1) / np.maximum(ws, 1e-12), y_mu_in)
            err_knn[k] += float(np.sum(np.abs(y_va - pred)))

    lam_seq_opt = min(lams_r, key=lambda l: err_rseq[l])
    lam_sm_opt = min(lams_r, key=lambda l: err_rsm[l])
    gm_opt, lam_k_opt = min(err_krr, key=lambda k: err_krr[k])
    k_opt = min(ks_knn, key=lambda k: err_knn[k])

    # Final fit on full outer training fold -> predict outer test fold
    Xs_tr, Xs_te = standardize_fit_transform(X_seq_tr, X_seq_te)
    p_rseq = fit_predict_ridge(Xs_tr, y_tr, Xs_te, lam_seq_opt)

    voc_out = build_mod_vocab(u, max_cats=12)
    Xsm_tr, Xsm_te = standardize_fit_transform(
        np.hstack([X_seq_tr, encode_en_mod_features(u, voc_out)]),
        np.hstack([X_seq_te, encode_en_mod_features(b, voc_out)]),
    )
    p_rsm = fit_predict_ridge(Xsm_tr, y_tr, Xsm_te, lam_sm_opt)

    rng = np.random.default_rng(SEED + 10)
    sidx = rng.choice(len(Xsm_tr), size=min(len(Xsm_tr), 400), replace=False)
    med_d2 = scale_distance(Xsm_tr[sidx])
    g_opt = gm_opt / med_d2
    y_mu = float(np.mean(y_tr))
    K_tr = np.exp(-g_opt * sq_dists(Xsm_tr, Xsm_tr))
    K_tr[np.diag_indices(len(Xsm_tr))] += lam_k_opt
    alpha = np.linalg.solve(K_tr, y_tr - y_mu)
    p_krr = y_mu + np.exp(-g_opt * sq_dists(Xsm_te, Xsm_tr)) @ alpha

    U_tr = Xsm_tr / np.maximum(np.linalg.norm(Xsm_tr, axis=1, keepdims=True), 1e-12)
    U_te = Xsm_te / np.maximum(np.linalg.norm(Xsm_te, axis=1, keepdims=True), 1e-12)
    S_te = U_te @ U_tr.T
    ke = min(k_opt, S_te.shape[1])
    idx = neighbors(S_te, ke)
    vals = np.take_along_axis(S_te, idx, axis=1)
    w = np.maximum(vals, 0.0) ** 2
    ws = w.sum(axis=1)
    p_knn = np.where(ws > 1e-12, (w * y_tr[idx]).sum(axis=1) / np.maximum(ws, 1e-12), y_mu)

    return (
        {
            "Ridge_SeqOnly": p_rseq,
            "Ridge_SeqMod": p_rsm,
            "RBF_KRR_SeqMod": p_krr,
            "Sim_kNN_SeqMod": p_knn,
        },
        dict(lam_seq=lam_seq_opt, lam_sm=lam_sm_opt, krr_gm=gm_opt, krr_lam=lam_k_opt, knn_k=k_opt),
    )


# -------------------- STRICT ZERO-INNER-LEAKAGE CM MODELS --------------------
def predict_batched_knn(queries, reference, y_ref, k_list, batch_size: int = 1024):
    max_k = min(max(k_list), len(reference))
    out_preds = {k: np.empty(len(queries), dtype=np.float64) for k in k_list}
    y_mean = float(np.mean(y_ref))
    for start in range(0, len(queries), batch_size):
        end = min(start + batch_size, len(queries))
        S = queries[start:end] @ reference.T
        top_idx = neighbors(S, max_k)
        top_sim = np.take_along_axis(S, top_idx, axis=1)
        order = np.argsort(-top_sim, axis=1, kind="stable")
        s_idx = np.take_along_axis(top_idx, order, axis=1)
        s_sim = np.take_along_axis(top_sim, order, axis=1).astype(np.float64)
        for k in k_list:
            ke = min(k, max_k)
            w = np.maximum(s_sim[:, :ke], 0.0) ** 2
            ws = w.sum(axis=1)
            out_preds[k][start:end] = np.where(ws > 1e-12, (w * y_ref[s_idx[:, :ke]]).sum(axis=1) / np.maximum(ws, 1e-12), y_mean)
    return out_preds


def fit_nystrom_krr_single(X_tr, y_tr, X_te, gm_list, lam_list, m_landmarks: int = 1000, seed: int = SEED + 21):
    n = len(X_tr)
    rng = np.random.default_rng(seed)
    m = min(m_landmarks, n)
    Z = X_tr[rng.choice(n, size=m, replace=False)]
    sidx = rng.choice(n, size=min(n, 500), replace=False)
    med_d2 = scale_distance(X_tr[sidx])

    D2_tr_Z = sq_dists(X_tr, Z)
    D2_te_Z = sq_dists(X_te, Z)
    D2_ZZ = sq_dists(Z, Z)
    y_mu = float(np.mean(y_tr))
    yc = y_tr - y_mu

    preds = {}
    for gm in gm_list:
        g = gm / med_d2
        K_mm = np.exp(-g * D2_ZZ)
        K_mm[np.diag_indices(m)] += 1e-6
        ev, evec = np.linalg.eigh(K_mm)
        keep = ev > 1e-8
        proj = evec[:, keep] / np.sqrt(ev[keep])
        Phi_tr = np.exp(-g * D2_tr_Z) @ proj
        Phi_te = np.exp(-g * D2_te_Z) @ proj
        r_dim = Phi_tr.shape[1]
        PtP = Phi_tr.T @ Phi_tr
        Pty = Phi_tr.T @ yc
        for lam in lam_list:
            A_mat = PtP.copy()
            A_mat[np.diag_indices(r_dim)] += lam
            w = np.linalg.solve(A_mat, Pty)
            preds[(gm, lam)] = y_mu + Phi_te @ w
    return preds


def make_cm_fitter(X_mod_all: np.ndarray):
    def fit_cm_strict(u: pd.DataFrame, b: pd.DataFrame, X_seq_tr: np.ndarray, X_seq_te: np.ndarray, key: str):
        """Every inner CV fold independently fits condition encodings & z-score scaling."""
        inner_key = key if key in u.columns and u[key].notna().all() else "id"
        fids = inner_group_folds(u[inner_key].to_numpy(), n_splits=3, seed=SEED + 20)
        uniq_f = np.unique(fids)
        y_tr = u.y.to_numpy(dtype=float)
        tr_pos = u["_row_pos"].to_numpy()
        te_pos = b["_row_pos"].to_numpy()

        lams_r = (1.0, 10.0, 100.0, 1000.0, 10000.0)
        gamma_mults = (0.25, 1.0, 4.0)
        lams_k = (0.5, 5.0, 50.0)
        ks_knn = (5, 10, 20)

        err_rseq = {l: 0.0 for l in lams_r}
        err_rsm = {l: 0.0 for l in lams_r}
        err_krr = {(gm, l): 0.0 for gm in gamma_mults for l in lams_k}
        err_knn = {k: 0.0 for k in ks_knn}

        rng_q = np.random.default_rng(SEED + 25)
        for f in uniq_f:
            itr = np.flatnonzero(fids != f)
            iva = np.flatnonzero(fids == f)
            u_in, v_in = u.iloc[itr], u.iloc[iva]
            y_in, y_va = y_tr[itr], y_tr[iva]

            U_c, V_c = encode_cm_conditions(u_in, v_in)
            Xs_tr, Xs_va = standardize_fit_transform(np.hstack([U_c, X_seq_tr[itr]]), np.hstack([V_c, X_seq_tr[iva]]))
            for lam in lams_r:
                err_rseq[lam] += float(np.sum(np.abs(y_va - fit_predict_ridge(Xs_tr, y_in, Xs_va, lam))))

            Xsm_tr, Xsm_va = standardize_fit_transform(
                np.hstack([U_c, X_seq_tr[itr], X_mod_all[tr_pos[itr]]]),
                np.hstack([V_c, X_seq_tr[iva], X_mod_all[tr_pos[iva]]]),
            )
            for lam in lams_r:
                err_rsm[lam] += float(np.sum(np.abs(y_va - fit_predict_ridge(Xsm_tr, y_in, Xsm_va, lam))))

            krr_preds = fit_nystrom_krr_single(Xsm_tr, y_in, Xsm_va, gamma_mults, lams_k, m_landmarks=800, seed=SEED + 30 + int(f))
            for cfg, pred in krr_preds.items():
                err_krr[cfg] += float(np.sum(np.abs(y_va - pred)))

            # kNN inner validation (subsample validation query to 1500 max for speed)
            U_tr = (Xsm_tr / np.maximum(np.linalg.norm(Xsm_tr, axis=1, keepdims=True), 1e-12)).astype(np.float64)
            U_va = (Xsm_va / np.maximum(np.linalg.norm(Xsm_va, axis=1, keepdims=True), 1e-12)).astype(np.float64)
            q_sub = rng_q.choice(len(U_va), size=min(len(U_va), 1500), replace=False) if len(U_va) > 1500 else np.arange(len(U_va))
            knn_preds = predict_batched_knn(U_va[q_sub], U_tr, y_in, ks_knn)
            for k in ks_knn:
                err_knn[k] += float(np.sum(np.abs(y_va[q_sub] - knn_preds[k])))

        lam_seq_opt = min(lams_r, key=lambda l: err_rseq[l])
        lam_sm_opt = min(lams_r, key=lambda l: err_rsm[l])
        gm_opt, lam_k_opt = min(err_krr, key=lambda k: err_krr[k])
        k_opt = min(ks_knn, key=lambda k: err_knn[k])

        U_c, B_c = encode_cm_conditions(u, b)
        Xs_tr, Xs_te = standardize_fit_transform(np.hstack([U_c, X_seq_tr]), np.hstack([B_c, X_seq_te]))
        p_rseq = fit_predict_ridge(Xs_tr, y_tr, Xs_te, lam_seq_opt)

        Xsm_tr, Xsm_te = standardize_fit_transform(
            np.hstack([U_c, X_seq_tr, X_mod_all[tr_pos]]),
            np.hstack([B_c, X_seq_te, X_mod_all[te_pos]]),
        )
        p_rsm = fit_predict_ridge(Xsm_tr, y_tr, Xsm_te, lam_sm_opt)
        p_krr = fit_nystrom_krr_single(Xsm_tr, y_tr, Xsm_te, [gm_opt], [lam_k_opt], m_landmarks=1000, seed=SEED + 40)[(gm_opt, lam_k_opt)]

        U_tr = (Xsm_tr / np.maximum(np.linalg.norm(Xsm_tr, axis=1, keepdims=True), 1e-12)).astype(np.float64)
        U_te = (Xsm_te / np.maximum(np.linalg.norm(Xsm_te, axis=1, keepdims=True), 1e-12)).astype(np.float64)
        p_knn = predict_batched_knn(U_te, U_tr, y_tr, [k_opt])[k_opt]

        return (
            {
                "Ridge_SeqOnly": p_rseq,
                "Ridge_SeqMod": p_rsm,
                "RBF_KRR_SeqMod": p_krr,
                "Sim_kNN_SeqMod": p_knn,
            },
            dict(lam_seq=lam_seq_opt, lam_sm=lam_sm_opt, krr_gm=gm_opt, krr_lam=lam_k_opt, knn_k=k_opt),
        )

    return fit_cm_strict


# -------------------- METRICS, FIXED PAIRS & RESAMPLING --------------------
def metric(y, p):
    y = np.asarray(y, dtype=float)
    p = np.asarray(p, dtype=float)
    assert np.isfinite(y).all() and np.isfinite(p).all()
    r = rho = np.nan
    if len(y) > 1 and np.ptp(y) > 1e-11 and np.ptp(p) > 1e-11:
        r = float(np.corrcoef(y, p)[0, 1])
        rho = float(np.corrcoef(rankdata(y), rankdata(p))[0, 1])
    return dict(r=r, rho=rho, MAE=float(np.mean(np.abs(y - p))), RMSE=float(np.sqrt(np.mean((y - p) ** 2))))


def fixed_universe_concordance(b: pd.DataFrame, model_col: str, kind: str) -> dict:
    """Compute pairwise chemistry ordering concordance on the EXACT FIXED cohort-level
    pair universe (independent of split fold assignments!) using complete OOF predictions."""
    keys = ["raw_group", "pub"]
    if kind == "cm":
        keys += ["target", "cell", "dose", "tm"]
    x = b.dropna(subset=keys + ["form", "y", model_col])
    if x.empty:
        return dict(fixed_pairs=0, fixed_duplexes=0, fixed_targets=np.nan, fixed_pair_eq=np.nan, fixed_duplex_eq=np.nan, fixed_target_eq=np.nan)

    total_pairs, total_score = 0, 0.0
    dup_sc, tgt_sc = {}, {}
    for gkey, grp in x.groupby(keys, sort=False):
        if len(grp) < 2:
            continue
        forms = grp["form"].to_numpy()
        yv = grp["y"].to_numpy(dtype=float)
        pv = grp[model_col].to_numpy(dtype=float)
        n = len(yv)
        cnt, s_sum = 0, 0.0
        if n <= 400:
            ii, jj = np.triu_indices(n, k=1)
            mask = (forms[ii] != forms[jj]) & (yv[ii] != yv[jj])
            if np.any(mask):
                dy = yv[ii[mask]] - yv[jj[mask]]
                dp = pv[ii[mask]] - pv[jj[mask]]
                sc = np.where(np.abs(dp) <= 1e-12, 0.5, ((dy * dp) > 0).astype(float))
                cnt, s_sum = int(len(sc)), float(sc.sum())
        else:
            for i in range(n - 1):
                mask = (forms[i + 1 :] != forms[i]) & (yv[i + 1 :] != yv[i])
                if not np.any(mask):
                    continue
                dy = yv[i] - yv[i + 1 :][mask]
                dp = pv[i] - pv[i + 1 :][mask]
                sc = np.where(np.abs(dp) <= 1e-12, 0.5, ((dy * dp) > 0).astype(float))
                cnt += int(len(sc))
                s_sum += float(sc.sum())
        if cnt == 0:
            continue
        total_pairs += cnt
        total_score += s_sum
        rg = gkey[0]
        dup_sc.setdefault(rg, [0.0, 0])
        dup_sc[rg][0] += s_sum
        dup_sc[rg][1] += cnt
        if kind == "cm":
            tg = gkey[2]
            tgt_sc.setdefault(tg, [0.0, 0])
            tgt_sc[tg][0] += s_sum
            tgt_sc[tg][1] += cnt

    if total_pairs == 0:
        return dict(fixed_pairs=0, fixed_duplexes=0, fixed_targets=np.nan, fixed_pair_eq=np.nan, fixed_duplex_eq=np.nan, fixed_target_eq=np.nan)
    return dict(
        fixed_pairs=int(total_pairs),
        fixed_duplexes=len(dup_sc),
        fixed_targets=len(tgt_sc) if kind == "cm" else np.nan,
        fixed_pair_eq=total_score / total_pairs,
        fixed_duplex_eq=float(np.mean([s / c for s, c in dup_sc.values()])),
        fixed_target_eq=float(np.mean([s / c for s, c in tgt_sc.values()])) if kind == "cm" and tgt_sc else np.nan,
    )


def paired_group_bootstrap(by_df: pd.DataFrame, cohort: str, model: str, split_a: str, split_b: str, n_boot: int = 10000):
    """Paired group resampling (fixed scores) for MAE contrast: split_a - split_b."""
    a = by_df[(by_df.cohort == cohort) & (by_df.model == model) & (by_df.split == split_a)].set_index("group")
    b = by_df[(by_df.cohort == cohort) & (by_df.model == model) & (by_df.split == split_b)].set_index("group")
    common = sorted(set(a.index) & set(b.index))
    assert len(common) == len(a) == len(b)
    n_g = a.loc[common, "n"].to_numpy(dtype=float)
    d_mae = a.loc[common, "MAE"].to_numpy(dtype=float) - b.loc[common, "MAE"].to_numpy(dtype=float)
    obs_rec = float(np.sum(n_g * d_mae) / np.sum(n_g))
    obs_grp = float(np.mean(d_mae))

    rng = np.random.default_rng(BOOT_SEED)
    idx = rng.integers(0, len(common), size=(n_boot, len(common)))
    boot_n = n_g[idx]
    boot_d = d_mae[idx]
    b_rec = np.sum(boot_n * boot_d, axis=1) / np.sum(boot_n, axis=1)
    b_grp = np.mean(boot_d, axis=1)

    # Leave-one-group-out range
    logo_rec, logo_grp = [], []
    for i in range(len(common)):
        m = np.arange(len(common)) != i
        logo_rec.append(float(np.sum(n_g[m] * d_mae[m]) / np.sum(n_g[m])))
        logo_grp.append(float(np.mean(d_mae[m])))

    # Jointly evaluable within-group r across min-size thresholds
    ra = a.loc[common, "r"].to_numpy(dtype=float)
    rb = b.loc[common, "r"].to_numpy(dtype=float)
    valid = np.isfinite(ra) & np.isfinite(rb)
    within = {}
    for thresh in (1, 5, 10, 20):
        m = valid & (n_g >= thresh)
        if np.any(m):
            within[f"min_{thresh}"] = dict(
                n_groups=int(m.sum()),
                n_records=int(n_g[m].sum()),
                r_holdout=float(np.mean(ra[m])),
                r_id=float(np.mean(rb[m])),
                n_declined=int(np.sum(ra[m] < rb[m])),
            )

    return dict(
        cohort=cohort,
        model=model,
        holdout=split_a,
        baseline=split_b,
        n_groups=len(common),
        n_mae_higher=int(np.sum(d_mae > 0)),
        obs_rec_dMAE=obs_rec,
        ci_rec_lo=float(np.percentile(b_rec, 2.5)),
        ci_rec_hi=float(np.percentile(b_rec, 97.5)),
        logo_rec_min=min(logo_rec),
        logo_rec_max=max(logo_rec),
        obs_grp_dMAE=obs_grp,
        ci_grp_lo=float(np.percentile(b_grp, 2.5)),
        ci_grp_hi=float(np.percentile(b_grp, 97.5)),
        logo_grp_min=min(logo_grp),
        logo_grp_max=max(logo_grp),
        within_r=within,
    )


class StudyV2:
    def __init__(self, kind: str):
        self.kind = kind
        self.group = "ref" if kind == "ensirna" else "target"
        self.stats, self.by, self.logs = [], [], []
        self.info = {}

    def run_fold(self, t, tr, te, scheme, cohort, key, fold, X_seq_all, fit_fn):
        u, b = t.iloc[tr], t.iloc[te].copy()
        assert len(u) and len(b) and not set(u.id) & set(b.id)
        assert not set(u[key]) & set(b[key]), (scheme, fold, key)
        if key == "duplex":
            assert not set(u.raw_group) & set(b.raw_group)
        if key == "ref":
            assert not set(u.pub) & set(b.pub)
        if key == "target":
            assert b.target.nunique() == 1

        use = b.ref.notna()
        rec = dict(
            cohort=cohort, split=scheme, fold=int(fold), train=len(u), test=len(b), protected=key,
            intersection=0, id_intersection=0, known_reference=int(use.sum()),
            seen_reference=int(b.ref.isin(u.ref.dropna()).sum()),
            seen_duplex=int(b.raw_group.isin(u.raw_group).sum()), passed=True,
        )
        b["fold"] = fold
        b["Mean_Null"] = u.y.mean()
        b["Source_Mean"] = b.ref.map(u.groupby("ref").y.mean()).fillna(u.y.mean())
        if key == "ref":
            assert np.array_equal(b.Mean_Null, b.Source_Mean)
        b["seen"] = b.ref.isin(u.ref.dropna())
        b["seen_d"] = b.raw_group.isin(u.raw_group)

        preds, hp = fit_fn(u, b, X_seq_all[tr], X_seq_all[te], key)
        for mname, pvec in preds.items():
            b[mname] = np.round(pvec, 6)  # shared reporting and tie precision
        rec["hyperparams"] = hp
        # These hashes describe the exact held-out ordering, never export predictions.
        assert np.isfinite(b[MODELS].to_numpy()).all()
        audit=dict(rec,seed=getattr(self,'allocation_seed',SEED),
                   train_index_sha256=hashlib.sha256(np.asarray(tr,dtype='<i8').tobytes()).hexdigest(),
                   test_index_sha256=hashlib.sha256(np.asarray(te,dtype='<i8').tobytes()).hexdigest(),
                   prediction_sha256=hashlib.sha256(b[MODELS].to_numpy(dtype='<f8').tobytes()).hexdigest(),
                   abs_error={k:float(abs(b[k]-b.y).sum()) for k in MODELS})
        with (OUT/'fold_ledger.jsonl').open('a',encoding='utf-8') as stream:
            print(json.dumps(audit,sort_keys=True,allow_nan=False),file=stream)
        self.logs.append(rec)
        return b

    def summarize(self, b: pd.DataFrame, cohort: str, scheme: str, rep: int):
        gr = b[b[self.group].notna()].groupby(self.group, sort=True)
        for model in MODELS:
            head = dict(cohort=cohort, split=scheme, repeat=rep, model=model)
            vals = []
            for g, x in gr:
                row = dict(**head, group=g, n=len(x), n_ge5=len(x) >= 5, **metric(x.y, x[model]))
                vals.append(row)
                self.by.append(row)
            h = pd.DataFrame(vals)
            res = dict(
                **head, n=len(b), groups=len(gr),
                mapped=int(b[self.group].notna().sum()),
                seen_ref=int(b.seen.sum()),
                seen_duplex=int(b.seen_d.sum()),
            )
            for k, z in metric(b.y, b[model]).items():
                res["record_" + k] = z
                for tag, tab in [("macro", h), ("macro5", h[h.n_ge5])]:
                    res[tag + "_" + k] = float(tab[k].mean()) if tab[k].count() else np.nan
                    res[tag + "_n_" + k] = int(tab[k].count())
                res["shift_" + k] = res["macro_" + k] - z if len(b) == h.n.sum() else np.nan
            res.update(fixed_universe_concordance(b, model, self.kind))
            self.stats.append(res)

    def cv(self, t: pd.DataFrame, cohort: str, X_seq_all: np.ndarray, fit_fn):
        t = t.reset_index(drop=True)
        assert t.id.is_unique and t.ref.notna().all()
        schemes = [
            ("Random_ID_5fold", "id"),
            ("Duplex_Grouped_5fold", "duplex"),
            ("Reference_Grouped_5fold" if self.kind == "ensirna" else "Disclosure_Grouped_5fold", "ref"),
        ]
        if self.kind == "cm":
            schemes.append(("Target_LOTO", "target"))

        expected_pairs = None
        expected_dups = None
        for name, key in schemes:
            t0 = time.time()
            ids = partitions(t, key)
            assert len(np.unique(ids)) == (11 if key == "target" else 5)
            out = [self.run_fold(t, np.flatnonzero(ids != i), np.flatnonzero(ids == i), name, cohort, key, i + 1, X_seq_all, fit_fn) for i in sorted(np.unique(ids))]
            b = pd.concat(out).sort_index()
            assert b.index.equals(t.index) and b.id.is_unique and b.id.equals(t.id)
            self.summarize(b, cohort, name, 0)
            if cohort!='main_proxy':fold_audit(b,cohort,key,SEED)
            digest = audit_pairs(b,cohort,name)
            if expected_pairs is None: original_digest=digest
            assert digest==original_digest
            for i in np.unique(ids):
                audit_overlap(t[ids!=i],t[ids==i],cohort,name,int(i))
            if key=="ref": matched_sizes(t,ids,cohort,X_seq_all,fit_fn)
            # Hard assertion: fixed pair universe MUST be identical across all splits for the same cohort!
            last = self.stats[-1]
            if expected_pairs is None:
                expected_pairs, expected_dups = last["fixed_pairs"], last["fixed_duplexes"]
            else:
                assert last["fixed_pairs"] == expected_pairs and last["fixed_duplexes"] == expected_dups, (
                    f"Fixed pair universe mismatch in {cohort} {name}!"
                )
            print(f"  [{self.kind}] {cohort} | {name} done in {time.time() - t0:.1f}s (fixed pairs={expected_pairs}, dups={expected_dups})")

    def save(self, inputs):
        j = self.kind
        m = pd.DataFrame(self.stats)
        by_df = pd.DataFrame(self.by)
        m.to_csv(OUT / f"{j}_metrics.csv", index=False, float_format="%.12g", lineterminator="\n")
        by_df.to_csv(OUT / f"{j}_by_group.csv", index=False, float_format="%.12g", lineterminator="\n")
        self.info.update(
            status="DONE", seed=SEED, boot_seed=BOOT_SEED, preprocessing="nested",
            pair_evaluation="FIXED_COMMON_UNIVERSE_ON_COMPLETE_OOF",
            inputs={input_key(f): sha(f) for f in inputs},
            folds=self.logs, models=MODELS,
            versions=dict(python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__),
        )
        (OUT / f"{j}_summary.json").write_text(json.dumps(self.info, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n")
        return m, by_df


def main():
    t0 = time.time()
    # ---------------- 1. ENsiRNA-mod ----------------
    t, folds = load_en()
    x = pd.concat([*folds[0], t], ignore_index=True)
    parent = {}

    def root(a):
        while a in parent:
            a = parent[a]
        return a

    for a, bv in zip(x.raw_group, x.duplex):
        if pd.notna(bv) and root(a) != root(bv):
            parent[root(a)] = root(bv)

    def std_df(z):
        z = z.copy()
        z["duplex"] = z.raw_group.map(root)
        z["pub"] = z.ref
        return z

    y_en = std_df(x.dropna(subset=["ref"])).reset_index(drop=True)
    assert len(y_en) == 3272 and y_en.ref.nunique() == 44
    s_en = StudyV2("ensirna")
    challenge(t,folds[0])
    # Official 5 splits (train+valid -> test)
    for i, (tr, va) in enumerate(folds, 1):
        u = pd.concat([tr, va])
        z = std_df(pd.concat([u, t], ignore_index=True))
        X_seq_z = encode_sequence_features(z)
        b = s_en.run_fold(z, np.arange(len(u)), np.arange(len(u), len(z)), "Published_train_valid", "official", "id", i, X_seq_z, fit_en_strict)
        s_en.summarize(b[b.ref.notna()], "mapped_test_only", "Published_train_valid", i)
    print("  [ensirna] official 5 splits done")

    s_en.cv(y_en, "mapped", encode_sequence_features(y_en), fit_en_strict)
    y_en_wo = y_en[y_en.ref != "19282453"].reset_index(drop=True)
    s_en.cv(y_en_wo, "without19282453", encode_sequence_features(y_en_wo), fit_en_strict)
    en_m, en_by = s_en.save([DB, A / "en_files.csv", A / "test_88.xlsx"] + [A / f"{r}_88_{i}.xlsx" for r in ["train", "valid"] for i in range(1, 6)])

    # Optional anchor check EN
    if REF_INFLATION_DIR is not None:
        ref_en = pd.read_csv(REF_INFLATION_DIR / "ensirna_metrics.csv")
        check_anchor(en_m, ref_en)

    # ---------------- 2. CMsiRNAdb ----------------
    link = LINK
    edges = pd.read_csv(link, sep="\t").query("scope=='explicit_whole_text'")[["incorporating_candidate", "referenced_candidate"]].drop_duplicates()
    shared = dict(edges.to_numpy())
    c = connect()
    sql = """WITH sources AS (SELECT record_id,min(publication_number) pub
    FROM record_patents JOIN patents USING(patent_id)
    GROUP BY record_id HAVING count(distinct publication_number)=1)
    SELECT r.record_id id, co.construct_id construct_id, target_normalized target,
           bare_duplex_key duplex, pub, silencing_pct y, silencing_comparator op,
           form_id form, concentration_nM dose, time_h tm, cell_raw cell,
           UPPER(REPLACE(COALESCE(sense_sequence,''),'T','U')) sense_seq,
           UPPER(REPLACE(COALESCE(antisense_sequence,''),'T','U')) anti_seq
    FROM raw_records r JOIN constructs co USING(record_id)
    JOIN observations USING(record_id,construct_id)
    LEFT JOIN construct_reported_forms USING(construct_id)
    LEFT JOIN sources USING(record_id)
    WHERE dataset_id='cm_original_full' ORDER BY r.record_id"""
    x_cm = pd.read_sql_query(sql, c)
    targets = x_cm.target.value_counts().index[:11]
    x_cm = x_cm[x_cm.target.isin(targets) & x_cm.op.eq("=") & x_cm.y.between(0, 100) & x_cm.duplex.fillna("").ne("") & x_cm.form.fillna("").ne("") & x_cm.pub.fillna("").ne("")].copy()
    x_cm["raw_group"] = x_cm.duplex
    x_cm["ref"] = x_cm.pub.replace(shared)
    x_cm.target = x_cm.target.map({g: "T%02d" % (i + 1) for i, g in enumerate(sorted(targets))})
    y_cm = x_cm[x_cm.dose.gt(0) & x_cm.cell.fillna("").str.strip().ne("")].reset_index(drop=True)
    assert len(y_cm) == 32315
    X_seq_cm = encode_sequence_features(y_cm)
    X_mod_cm = encode_cm_mod_matrix(y_cm, c)
    c.close()
    y_cm["_row_pos"] = np.arange(len(y_cm))

    s_cm = StudyV2("cm")
    s_cm.cv(y_cm, "main_proxy", X_seq_cm, make_cm_fitter(X_mod_cm))
    cm_m, cm_by = s_cm.save([DB, link])

    # Optional anchor check CM
    if REF_INFLATION_DIR is not None:
        ref_cm = pd.read_csv(REF_INFLATION_DIR / "cm_metrics.csv")
        check_anchor(cm_m, ref_cm)

    # ---------------- 3. Paired group bootstrap & within-group r for ALL models ----------------
    boot_rows = []
    for mod in MODELS:
        boot_rows.append(paired_group_bootstrap(en_by, "mapped", mod, "Reference_Grouped_5fold", "Random_ID_5fold"))
        boot_rows.append(paired_group_bootstrap(en_by, "mapped", mod, "Duplex_Grouped_5fold", "Random_ID_5fold"))
        boot_rows.append(paired_group_bootstrap(en_by, "without19282453", mod, "Reference_Grouped_5fold", "Random_ID_5fold"))
        boot_rows.append(paired_group_bootstrap(cm_by, "main_proxy", mod, "Duplex_Grouped_5fold", "Random_ID_5fold"))
        boot_rows.append(paired_group_bootstrap(cm_by, "main_proxy", mod, "Disclosure_Grouped_5fold", "Random_ID_5fold"))
        boot_rows.append(paired_group_bootstrap(cm_by, "main_proxy", mod, "Target_LOTO", "Random_ID_5fold"))
    (OUT / "bootstrap_and_within_group.json").write_text(
        json.dumps(boot_rows, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    )
    print(f"Completed in {time.time() - t0:.1f} s. Anchor checks enabled: {REF_INFLATION_DIR is not None}")


# Version 7. Aggregate-only evaluation diagnostics, no record-level exports.
audits={k:[] for k in ['components','moves','layers','clusters','pair_blocks','overlap','size_controls','challenge','pair_membership']}
def fold_audit(b,co,split,seed):
    assert b.id.is_unique
    for ref,t in b.groupby('ref'):
        n=len(t)
        if n<2:continue
        f=t.fold.to_numpy()
        y=t.y.to_numpy(float)
        yc=y-y.mean()
        _,ix,k=np.unique(f,return_inverse=True,return_counts=True)
        ym=np.bincount(ix,weights=yc)/k
        cross=(n*n-k@k)//2
        for model in MODELS:
            p=t[model].to_numpy(float)
            pc=p-p.mean()
            pm=np.bincount(ix,weights=pc)/k
            den=np.linalg.norm(pc)*np.linalg.norm(yc)
            total=yc@pc
            inside=(yc-ym[ix])@(pc-pm[ix])
            between=np.dot(k*ym,pm)
            assert np.isclose(inside+between,total,rtol=1e-9,atol=1e-7)
            if model=='Source_Mean' and len(k)>1:
                assert np.allclose(p,y.mean()-ym[ix]*k[ix]/(n-k[ix]),rtol=0,atol=1e-8)
                assert abs(inside)<1e-7 and np.isclose(total,-np.sum(k*k*ym**2/(n-k)),atol=1e-7)
            valid=np.ptp(p)>1e-12 and np.ptp(y)>1e-12
            vals=[v/den if valid else np.nan for v in [total,inside,between]]
            audits['components'].append(dict(cohort=co,split=split,seed=seed,source=ref,n=n,folds=len(k),cross=int(cross),model=model,r=vals[0],within=vals[1],between=vals[2]))

def small_control(t,fid,co,X,fn,seed):
    rng=np.random.default_rng(seed+170)
    size=t.groupby('ref').id.transform('size').to_numpy()
    eligible=(size>=2)&(size<=9)
    assert eligible.sum()==91
    g=fid.copy()
    for ref in sorted(t.loc[eligible,'ref'].unique()):
        ii=np.flatnonzero(t.ref.to_numpy()==ref)
        freq=np.bincount(fid[ii],minlength=5)
        dest=rng.choice(np.flatnonzero(freq==freq.max()))
        g[ii]=dest
    diff=np.bincount(g)-np.bincount(fid)
    to_move=[];targets=[]
    for j,d in enumerate(diff):
        if d>0:to_move.extend(rng.choice(np.flatnonzero((g==j)&(size>=10)),size=d,replace=False))
        elif d<0:targets.extend([j]*(-d))
    g[np.asarray(to_move,int)]=rng.permutation(targets)
    assert np.array_equal(np.bincount(g),np.bincount(fid))
    z=StudyV2('ensirna');z.allocation_seed=seed;out=[]
    for i in range(5):
        assert not set(t.loc[(g==i)&eligible,'ref'])&set(t.loc[g!=i,'ref'])
        out.append(z.run_fold(t,np.flatnonzero(g!=i),np.flatnonzero(g==i),'same_fold',co,'id',i+1,X,fn))
    b=pd.concat(out).sort_index()
    assert b.id.equals(t.id)
    fold_audit(b,co,'same_fold',seed)
    audits['moves'].append(dict(seed=seed,small=int(((fid!=g)&eligible).sum()),other=len(to_move),folds='/'.join(map(str,np.bincount(g))),protected=int(eligible.sum())))
    pd.DataFrame(audits['components']).to_csv(OUT/'components.csv',index=False)

def audit_pairs(b,co,scheme):
    keys=['raw_group','pub']+(['target','cell','dose','tm'] if co=='main_proxy' else [])
    digest=hashlib.sha256()
    blocks={}
    groups={}
    units={}
    layer={}
    disclosures={}
    for key,q in b.dropna(subset=keys+['form','y']).groupby(keys,sort=False):
        if len(q)<2:continue
        ii,jj=np.triu_indices(len(q),1)
        f=q.form.to_numpy();y=q.y.to_numpy()
        mask=(f[ii]!=f[jj])&(y[ii]!=y[jj])
        i,j=ii[mask],jj[mask]
        if len(i)==0:continue
        ix=q.index.to_numpy()
        digest.update(np.column_stack([ix[i],ix[j]]).astype('<i8').tobytes())
        folds=q.fold.to_numpy()
        vals=[len(i),int((folds[i]!=folds[j]).sum())]
        for model in MODELS[3:]:
            p=q[model].to_numpy();delta=p[i]-p[j]
            vals.append(float(np.where(abs(delta)<=1e-12,.5,(delta*(y[i]-y[j])>0)).sum()))
        blocks.setdefault(key[0],np.zeros(5))[:] += vals
        cluster=key[2] if co=='main_proxy' else key[1]
        unit=(key[0],groups.setdefault(cluster,len(groups)))
        units.setdefault(unit,np.zeros(5))[:] += vals
        assert q.ref.nunique()==1
        raw=q.ref.iloc[0]
        origin=disclosures.setdefault(raw,len(disclosures)) if co=='main_proxy' else raw
        layer.setdefault((*unit,origin),np.zeros(5))[:] += vals
    indices={d:i for i,d in enumerate(blocks)}
    for (d,g,o),vals in layer.items():
        n,cross,*points=vals
        audits['layers'].append(dict(cohort=co,split=scheme,block=indices[d],cluster=g,source=o,pairs=int(n),cross=int(cross),**dict(zip(['Ridge','KRR','kNN'],points))))
    for (d,g),vals in units.items():
        n,cross,*points=vals
        audits['clusters'].append(dict(cohort=co,split=scheme,block=indices[d],cluster=g,pairs=int(n),cross=int(cross),**dict(zip(['Ridge','KRR','kNN'],points))))
    for k,vals in enumerate(blocks.values()):
        n,cross,*points=vals
        if not scheme.startswith('Random'):assert not cross
        audits['pair_blocks'].append(dict(cohort=co,split=scheme,block=k,pairs=int(n),cross=int(cross),**dict(zip(['Ridge','KRR','kNN'],points))))
    h=digest.hexdigest()
    audits['pair_membership'].append(dict(cohort=co,split=scheme,digest=h))
    return h

def guides(x):
    return x.anti_seq.fillna('').astype(str).str.upper().str.replace('T','U',regex=False)
def distances(a,b):
    # Full-length, equal-length Hamming screen. 98 = no length comparator, 99 = invalid.
    from scipy.spatial.distance import cdist
    a=guides(a);b=guides(b)
    valid=a[a.str.fullmatch('[ACGU]+')].drop_duplicates()
    mapping={}
    for length,vs in valid.groupby(valid.str.len()):
        pool=b[(b.str.len()==length)&b.str.fullmatch('[ACGU]+')].drop_duplicates()
        if not len(pool):mapping.update(dict.fromkeys(vs,98));continue
        def matrix(t):return np.frombuffer(''.join(t).encode(),dtype=np.uint8).reshape(-1,length)
        ref=matrix(pool)
        for j in range(0,len(vs),256):
            z=vs.iloc[j:j+256]
            v=np.rint(cdist(matrix(z),ref,'hamming').min(axis=1)*length).astype(int)
            mapping.update(dict(zip(z,v)))
    return a.map(mapping).fillna(99).astype(int).to_numpy()

def audit_overlap(train,test,co,split,fold):
    ds=distances(test,train)
    same=test.raw_group.isin(train.raw_group).to_numpy()
    seen=test.ref.isin(train.ref.dropna()).to_numpy()
    audits['overlap'].append(dict(cohort=co,split=split,fold=fold,train=len(train),test=len(test),id_shared=int(test.id.isin(train.id).sum()),same_duplex=int(same.sum()),source=int(seen.sum()),unknown_source=int(test.ref.isna().sum()),invalid=int((ds==99).sum()),no_length=int((ds==98).sum()),**{'le'+str(k):int((ds<=k).sum()) for k in range(4)},joint_unseen=int(((ds>3)&(ds<98)&~same&~seen&test.ref.notna().to_numpy()).sum())))
def challenge(test,fold):
    dev=pd.concat(fold,ignore_index=True)
    assert not set(dev.id)&set(test.id)
    audit_overlap(dev,test,'official','published',1)
    t=test[test.ref.notna()].copy()
    audit_overlap(dev,t,'linked','published',1)
    t=t[guides(t).str.fullmatch('[ACGU]+')].copy()
    a=dev[dev.ref.notna()].copy()
    a=a[guides(a).str.fullmatch('[ACGU]+')].copy()
    a=a[~a.ref.isin(t.ref)&~a.raw_group.isin(t.raw_group)].copy()
    a=a[distances(a,t)>3].copy()
    audit_overlap(a,t,'linked','purged',1)
    print('challenge',len(a),a.ref.nunique(),len(t),flush=True)
    if a.ref.nunique()<3:return
    assert not set(a.ref)&set(t.ref) and not set(a.raw_group)&set(t.raw_group) and (distances(t,a)>3).all()
    z=pd.concat([a,t],ignore_index=True);z['pub']=z.ref
    b=StudyV2('ensirna').run_fold(z,np.arange(len(a)),np.arange(len(a),len(z)),'purged','linked','ref',1,encode_sequence_features(z),fit_en_strict)
    for model in MODELS:
        audits['challenge'].append(dict(model=model,train=len(a),references=a.ref.nunique(),test=len(t),test_references=t.ref.nunique(),MAE=np.mean(abs(b[model]-b.y)),r=b[model].corr(b.y) if b[model].nunique()>1 else np.nan))

def matched_sizes(t,ids,co,X,fn):
    for seed in range(20261217,20261217+(3 if co=='main_proxy' else 5)):
        perm=np.random.default_rng(seed).permutation(len(t))
        for control in (['matched'] if co=='main_proxy' else ['balanced','matched']):
            sizes=np.bincount(ids) if control=='matched' else np.bincount(partitions(t,'id'))
            fid=np.empty(len(t),dtype=int);fid[perm]=np.repeat(np.arange(5),sizes)
            assert np.array_equal(np.bincount(fid),sizes)
            z=StudyV2('cm' if co=='main_proxy' else 'ensirna')
            z.allocation_seed=seed
            out=[z.run_fold(t,np.flatnonzero(fid!=i),np.flatnonzero(fid==i),control,co,'id',i+1,X,fn) for i in range(5)]
            b=pd.concat(out).sort_index()
            assert b.id.equals(t.id)
            if co=='mapped' and control=='balanced':
                fold_audit(b,co,control,seed)
                small_control(t,fid,co,X,fn,seed)
            for model in MODELS:
                audits['size_controls'].append(dict(cohort=co,model=model,seed=seed,allocation=control,sizes='/'.join(map(str,sizes)),MAE=float(abs(b.y-b[model]).mean())))
            pd.DataFrame(audits['size_controls']).to_csv(OUT/'size_controls.csv',index=False)
            print(co,seed,control,'complete',flush=True)


def parse_args():
    p = argparse.ArgumentParser(
        description="Run archived 6-model siRNA evaluation benchmark with fixed pair universes and 10,000-draw paired group resampling."
    )
    p.add_argument("--db", type=Path, required=True, help="Path to read-only SQLite database (sirna_atlas_v0.3.sqlite).")
    p.add_argument("--en-dir", type=Path, required=True, help="Directory containing ENsiRNA-mod Excel splits and en_files.csv.")
    p.add_argument("--disclosure-links", type=Path, required=True, help="Path to matched_clauses.tsv for CMsiRNAdb patent incorporation grouping.")
    p.add_argument("--out-dir", type=Path, required=True, help="Output directory for metrics CSVs and JSON summaries.")
    p.add_argument("--ref-inflation-dir", type=Path, default=None, help="Optional directory containing baseline Mean_Null/Source_Mean CSVs for exact anchor checking.")
    p.add_argument("--projection-sha", help="SHA256 from the validated local projection builder")
    p.add_argument("--dry-run", action="store_true", help="Validate all input paths and exit without fitting models.")
    return p.parse_args()


def check_anchor(scores, reference):
    cols = ["cohort", "split", "repeat", "model"]
    left = scores[scores.model.isin(["Mean_Null", "Source_Mean"])]
    joined = left.merge(reference, on=cols, how="left", validate="one_to_one", suffixes=("_new","_ref"))
    delta = (joined.record_MAE_new - joined.record_MAE_ref).abs()
    if not len(delta) or not np.isfinite(delta).all() or delta.max() >= 1e-9:
        raise ValueError("Incomplete or divergent controls")
    print(f"Control rows: {len(delta)}, maximum absolute MAE difference: {delta.max():.12g}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    args = parse_args()
    DB = args.db.resolve()
    A = args.en_dir.resolve()
    LINK = args.disclosure_links.resolve()
    OUT = args.out_dir.resolve()
    REF_INFLATION_DIR = args.ref_inflation_dir.resolve() if args.ref_inflation_dir else None
    VERIFY_DB_SHA = True
    if args.projection_sha:
        EXPECTED_DB_SHA = args.projection_sha
        HASHES["sirna_atlas_v0.3.sqlite"] = EXPECTED_DB_SHA

    required = [DB, LINK, A / "en_files.csv", A / "test_88.xlsx"] + [A / f"{r}_88_{i}.xlsx" for r in ["train", "valid"] for i in range(1, 6)]
    if any(Path(str(DB) + suffix).exists() for suffix in ("-wal", "-journal")):
        raise SystemExit("Database has a sidecar. Use the immutable snapshot.")
    for path in required:
        if not path.is_file():
            raise SystemExit(f"Missing input: {path.name}")
        if path == DB and not VERIFY_DB_SHA:
            print("WARNING: database digest check explicitly disabled")
            continue
        if sha(path) != HASHES[Path(input_key(path)).name]:
            raise SystemExit(f"SHA-256 mismatch: {path.name}")
    if REF_INFLATION_DIR:
        for prefix in ("ensirna", "cm"):
            pd.read_csv(REF_INFLATION_DIR / (prefix+"_metrics.csv"), nrows=1,
                        usecols=["cohort","split","repeat","model","record_MAE"])
    if OUT.exists() and (not OUT.is_dir() or any(OUT.iterdir())):
        raise SystemExit("Use a new or empty output directory.")
    if args.dry_run:
        print(f"Preflight passed for {len(required)} paths. Database digest verified: {VERIFY_DB_SHA}")
        raise SystemExit(0)
    OUT.mkdir(parents=True, exist_ok=True)
    main()
    for name,rows in audits.items():
        pd.DataFrame(rows).to_csv(OUT/(name+".csv"),index=False)
