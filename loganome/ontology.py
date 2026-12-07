"""Map free-text sample labels to UBERON / Cell Ontology terms and roll them up to broad tissue groups.

Matching: normalized exact match to term names and EXACT/RELATED synonyms, then TF-IDF character
n-gram nearest neighbour with a similarity score. Groups come from the is_a + part_of ancestor closure.
"""
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import polars as pl

# broad groups, most specific first: a term takes the first group among its ancestors
GROUPS = [
    ("UBERON:0000966", "retina"), ("UBERON:0000970", "eye"), ("UBERON:0000007", "pituitary gland"),
    ("UBERON:0002240", "spinal cord"), ("UBERON:0000955", "brain"), ("UBERON:0000045", "ganglion"),
    ("UBERON:0001016", "nervous system"), ("UBERON:0002107", "liver"), ("UBERON:0007132", "head kidney"), ("UBERON:0002113", "kidney"),  # teleost head kidney is the main hematopoietic organ
    ("UBERON:0000948", "heart"), ("UBERON:0002048", "lung"), ("UBERON:0001004", "respiratory system"), ("UBERON:0002535", "gill"),
    ("UBERON:0001013", "adipose tissue"), ("UBERON:0001134", "skeletal muscle"), ("UBERON:0001630", "skeletal muscle"), ("UBERON:0002385", "muscle"),  # muscle organs are skeletal unless under heart etc.
    ("UBERON:0002106", "spleen"), ("UBERON:0002370", "thymus"), ("UBERON:0000029", "lymph node"),
    ("UBERON:0002371", "bone marrow"), ("UBERON:0000178", "blood"), ("UBERON:0002193", "immune organ"), ("UBERON:0002097", "skin"),
    ("UBERON:0001911", "mammary gland"), ("UBERON:0000310", "mammary gland"), ("UBERON:0000945", "stomach"), ("UBERON:0001043", "esophagus"),
    ("UBERON:0000160", "intestine"), ("UBERON:0001555", "digestive tract"), ("UBERON:0001007", "digestive tract"), ("UBERON:0001264", "pancreas"), ("UBERON:0002369", "adrenal gland"),
    ("UBERON:0002046", "thyroid gland"), ("UBERON:0000473", "testis"), ("UBERON:0000992", "ovary"), ("UBERON:0000991", "gonad"),
    ("UBERON:0000995", "uterus"), ("UBERON:0001987", "placenta"), ("UBERON:0004716", "conceptus"), ("UBERON:0002367", "prostate gland"),
    ("UBERON:0001255", "urinary bladder"), ("UBERON:0000990", "reproductive system"), ("UBERON:0001981", "blood vessel"), ("UBERON:0001474", "bone"),
    ("UBERON:0002418", "cartilage"), ("UBERON:0001434", "skeletal system"), ("UBERON:0008897", "fin"), ("UBERON:0000922", "embryo"), ("UBERON:0000068", "embryo"),
    ("UBERON:0000105", "whole organism"), ("UBERON:0000463", "organism substance"),
    # cell types that identify an organ
    ("CL:0000182", "liver"), ("CL:0000746", "heart"), ("CL:0000169", "pancreas"), ("CL:0000084", "hematopoietic cells"),
    ("CL:0000988", "hematopoietic cells"), ("CL:0002319", "neural cells"), ("CL:0000034", "stem cells"),
    ("CL:0000057", "fibroblasts"), ("CL:0000066", "epithelial cells"), ("CL:0000187", "muscle cells"),
    ("CL:0000586", "germ cells"), ("CL:0000000", "other cells"),
]
WHOLE = {"UBERON:0000468", "UBERON:0002548", "UBERON:0007023"}  # multicellular organism, larva, adult organism
STOP = {"tissue", "tissues", "sample", "samples", "whole", "the", "of", "total", "rna", "from", "normal", "adult", "cells",
        # species words and processing qualifiers that appear in labels but not in anatomy terms
        "zebrafish", "rat", "rats", "macaque", "rhesus", "monkey", "mouse", "pig", "porcine", "bovine", "cow", "cattle",
        "sheep", "ovine", "goat", "caprine", "chicken", "chick", "salmon", "trout", "rainbow", "canine", "dog", "horse",
        "equine", "rabbit", "hamster", "frog", "xenopus", "duck", "quail", "turkey", "primary", "sorted", "facs",
        "dissociated", "cultured", "isolated", "derived", "slice", "slices", "biopsy"}

# named cell lines: (regex, UBERON/CL term of the tissue of origin, sample type); applied before ontology matching
CELL_LINES = [
    (r"\bcho\b|\bcho[- ]?(k1|s|dg44|dxb11)|chinese hamster ovary", "UBERON:0000992"),  # CHO: ovary
    (r"\bvero\b", "UBERON:0002113"), (r"\bmdck\b", "UBERON:0002113"), (r"\bpk[- ]?15\b", "UBERON:0002113"),
    (r"\bmarc[- ]?145\b", "UBERON:0002113"), (r"\bbhk[- ]?21\b|\bbhk\b", "UBERON:0002113"), (r"\bcos[- ]?[17]\b", "UBERON:0002113"),
    (r"\bdf[- ]?1\b", "CL:0000057"), (r"\brtgill[- ]?w1\b", "UBERON:0002535"), (r"\brtl[- ]?w1\b", "UBERON:0002107"),
    (r"\bzf4\b|\bpac2\b", "CL:0000057"), (r"\bipec[- ]?j2\b", "UBERON:0000160"), (r"\bmdbk\b", "UBERON:0002113"),
    (r"\bcrfk\b", "UBERON:0002113"), (r"\bpc[- ]?12\b", "UBERON:0002369"), (r"\bh9c2\b", "UBERON:0000948"),
    (r"\bins[- ]?1e?\b", "UBERON:0001264"), (r"\bxtc\b|\ba6 cells?\b", "UBERON:0002113"),
]


def label_family(label: str) -> str:
    """Strip replicate/sample numbering and animal_hemisphere_ prefixes so that related labels can be
    harmonized: "34_l_46v_rep1" -> "46v", "tcc1506 rep2" -> "tcc", "follicle 11" -> "follicle"."""
    s = re.sub(r"[\s_#.()-]*(\(?replicate\s*\d+\)?|rep\s*\d+)$", "", label)
    code = re.sub(r"^[a-z0-9]+_[lr]_", "", s)
    if code != s:  # area codes such as f1/f2, v1/v4: the digits are meaningful
        return code
    stem = re.sub(r"[\s_#.-]*\d+(\.\d+)?(#\d+)?$", "", s).strip()
    return stem if len(stem) >= 3 else s


def cell_line_term(label: str):
    for pat, term in CELL_LINES:
        if re.search(pat, label):
            return term
    return None


SAMPLE_TYPES = [  # first matching rule wins
    ("organoid", r"organoid|spheroid|assembloid"),
    ("stem cell-derived", r"\bipsc|\bips\b|\bips-|induced pluripotent|embryonic stem|\besc\b|hesc|\bipsc-derived"),
    ("cell line", r"cell line|\bline\b|-w1\b|" + "|".join(p for p, _ in CELL_LINES)),
    ("cells", r"\bprimary\b|cultured|\bculture|\bsorted\b|\bfacs\b|dissociated|\bcells?\b|lavage|\bbal\b"),
    ("whole organism", r"whole (larva|larvae|embryo|body|fish|animal|organism)|^larvae?$|^embryos?$|whole body|whole fish"),
]


def sample_type(label: str) -> str:
    if label in (None, "", "unknown"):
        return "unknown"
    for name, pat in SAMPLE_TYPES:
        if re.search(pat, label):
            return name
    return "tissue"


def parse_obo(path: str | Path) -> dict:
    """Minimal OBO reader: id -> {name, syn: [str], parents: set of is_a and part_of targets}."""
    terms, cur = {}, None
    for line in open(path, encoding="utf-8"):
        line = line.rstrip("\n")
        if line == "[Term]":
            cur = {"name": None, "syn": [], "parents": set(), "obsolete": False}
            continue
        if line.startswith("[") or not line:
            if cur and cur.get("id"):
                terms[cur["id"]] = cur
            cur = None if line.startswith("[") else cur
            continue
        if cur is None or ": " not in line:
            continue
        k, v = line.split(": ", 1)
        if k == "id":
            cur["id"] = v
        elif k == "name":
            cur["name"] = v
        elif k == "synonym":
            m = re.match(r'"(.*)" (EXACT|RELATED)', v)
            if m:
                cur["syn"].append(m.group(1))
        elif k == "is_a":
            cur["parents"].add(v.split(" ")[0])
        elif k == "relationship" and v.startswith("part_of "):
            cur["parents"].add(v.split(" ")[1])
        elif k == "is_obsolete" and v == "true":
            cur["obsolete"] = True
    if cur and cur.get("id"):
        terms[cur["id"]] = cur
    return {t: d for t, d in terms.items() if not d["obsolete"] and d["name"]}


def ancestors(terms: dict) -> dict:
    memo = {}

    def go(t):
        if t in memo:
            return memo[t]
        memo[t] = set()
        out = {t}
        for p in terms.get(t, {}).get("parents", ()):
            out |= go(p)
        memo[t] = out
        return out
    for t in terms:
        go(t)
    return memo


def normalize(s: str) -> str:
    s = s.lower().replace("_", " ").replace("-", " ")
    s = re.sub(r"[^a-z0-9 ]+", " ", s)
    words = [w for w in s.split() if w not in STOP]
    return " ".join(words)


def singular(s: str) -> str:
    return " ".join(w[:-1] if len(w) > 3 and w.endswith("s") and not w.endswith("ss") else w for w in s.split())


class Matcher:
    def __init__(self, terms: dict):
        from sklearn.feature_extraction.text import TfidfVectorizer
        self.terms = terms
        self.anc = ancestors(terms)
        self.exact = {}
        # all names first, then synonyms, so a term's own name wins over another term's synonym
        # (otherwise "lung" matched the synonym "lungs" of "pair of lungs")
        for field in ("name", "syn"):
            for t, d in terms.items():
                for s in ([d["name"]] if field == "name" else d["syn"]):
                    for k in {normalize(s), singular(normalize(s))}:
                        if k and k not in self.exact:
                            self.exact[k] = t
        self.keys = list(self.exact)
        self.vec = TfidfVectorizer(analyzer="char_wb", ngram_range=(3, 5), min_df=1)
        self.M = self.vec.fit_transform(self.keys)
        self.group_of = {}
        for t in terms:
            a = self.anc.get(t, {t})
            self.group_of[t] = next((g for gid, g in GROUPS if gid in a), None)
        # "whole organism" only for terms that are an organism, not for every part of one
        for t in WHOLE:
            self.group_of[t] = "whole organism"

    def candidates(self, query: str, k: int = 8) -> list:
        """Nearest term names/synonyms to a free-text query: [(term_id, term_name, matched key, score)]."""
        q = normalize(query) or query.lower()
        out, seen = [], set()
        for kk in (q, singular(q)):
            if kk in self.exact and self.exact[kk] not in seen:
                t = self.exact[kk]
                seen.add(t)
                out.append((t, self.terms[t]["name"], kk, 1.0))
        sc = (self.vec.transform([q]) @ self.M.T).toarray().ravel()
        for j in np.argsort(-sc)[:4 * k]:
            t = self.exact[self.keys[j]]
            if t not in seen and sc[j] > 0:
                seen.add(t)
                out.append((t, self.terms[t]["name"], self.keys[j], float(sc[j])))
            if len(out) >= k:
                break
        return out

    def match(self, labels: list, min_score: float = 0.8) -> pl.DataFrame:
        rows, todo = [], []
        for lab in labels:
            cands = [lab] + ([lab.split(":", 1)[1]] if ":" in lab else [])
            hit = None
            for c in cands:
                k = normalize(c)
                for kk in (k, singular(k)):
                    if kk in self.exact:
                        hit = self.exact[kk]
                        break
                if hit:
                    break
            if hit:
                rows.append((lab, hit, "exact", 1.0))
            else:
                todo.append(lab)
        if todo:
            q = [normalize(l.split(":", 1)[1] if ":" in l else l) or l.lower() for l in todo]
            S = (self.vec.transform(q) @ self.M.T).tocsr()
            for i, lab in enumerate(todo):
                row = S.getrow(i)
                if row.nnz == 0:
                    rows.append((lab, None, "none", 0.0))
                    continue
                j = row.indices[np.argmax(row.data)]
                sc = float(row.data.max())
                rows.append((lab, self.exact[self.keys[j]] if sc >= min_score else None, "fuzzy" if sc >= min_score else "none", sc))
        df = pl.DataFrame(rows, orient="row", schema=["label", "term_id", "method", "score"])
        return df.with_columns(
            pl.col("term_id").replace_strict({t: d["name"] for t, d in self.terms.items()}, default=None).alias("term_name"),
            pl.col("term_id").replace_strict(self.group_of, default=None).alias("group"))
