"""Standalone LRAT (RUP-hint) proof checker. Usage: lrat_check.py formula.cnf proof.lrat
Accepts text LRAT: 'id lits... 0 hints... 0' (addition) and 'id d ids... 0' (deletion).
Rejects negative (RAT) hints. Verifies that the empty clause is derived."""
import sys

def main(cnf, prf):
    db = {}
    nid = 0
    with open(cnf) as fh:
        for line in fh:
            if line.startswith(("c", "p")) or not line.strip():
                continue
            lits = [int(x) for x in line.split()]
            assert lits[-1] == 0
            nid += 1
            db[nid] = tuple(lits[:-1])
    n_orig = nid
    added = 0
    empty = False
    with open(prf) as fh:
        for line in fh:
            tok = line.split()
            if not tok or tok[0] == "c":
                continue
            cid = int(tok[0])
            if tok[1] == "d":
                for x in tok[2:]:
                    k = int(x)
                    if k == 0:
                        break
                    db.pop(k, None)
                continue
            nums = [int(x) for x in tok[1:]]
            z = nums.index(0)
            lits = nums[:z]
            hints = nums[z + 1:]
            assert hints[-1] == 0, "missing hint terminator"
            hints = hints[:-1]
            assign = set(-l for l in lits)  # literals currently TRUE
            ok = False
            for h in hints:
                if h < 0:
                    raise SystemExit("RAT hint not supported")
                C = db[h]
                unit = None
                nfree = 0
                for l in C:
                    if l in assign:
                        raise SystemExit(f"hint {h} satisfied at lemma {cid}")
                    if -l in assign:
                        continue
                    nfree += 1
                    unit = l
                    if nfree > 1:
                        break
                if nfree == 0:
                    ok = True
                    break
                if nfree > 1:
                    raise SystemExit(f"hint {h} not unit at lemma {cid}")
                assign.add(unit)
            if not ok:
                raise SystemExit(f"lemma {cid} not RUP-derived")
            assert cid not in db, "id reuse"
            db[cid] = tuple(lits)
            added += 1
            if not lits:
                empty = True
                break
    print({"original_clauses": n_orig, "lemmas_checked": added, "EMPTY_CLAUSE_DERIVED": empty,
           "VERIFIED_UNSAT": empty})
    return 0 if empty else 1

if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2]))
