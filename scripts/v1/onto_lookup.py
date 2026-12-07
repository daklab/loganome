"""Look up UBERON / Cell Ontology terms for free-text queries (one per line on stdin, or as arguments).

Prints, per query, candidate terms (id, name, matched name or synonym, score), and for an ID query
(UBERON:... or CL:...) its name and ancestors' tissue group.
usage: python scripts/v1/onto_lookup.py "dorsolateral prefrontal cortex" "CL:0000182"
"""
import sys

from loganome import ontology as O

terms = O.parse_obo("data/ontology/uberon-basic.obo")
terms.update({t: d for t, d in O.parse_obo("data/ontology/cl-basic.obo").items() if t.startswith("CL:")})
M = O.Matcher(terms)
qs = sys.argv[1:] or [l.strip() for l in sys.stdin if l.strip()]
for q in qs:
    if q in terms:
        print(f"## {q}\t{terms[q]['name']}\tgroup={M.group_of.get(q)}")
        continue
    print(f"## {q}")
    for t, name, key, sc in M.candidates(q):
        print(f"{t}\t{name}\t[{key}]\t{sc:.2f}\tgroup={M.group_of.get(t)}")
