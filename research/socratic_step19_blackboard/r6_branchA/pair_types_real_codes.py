"""Diagnostic: class histograms (|diff| = 0,1,2,3 per coordinate) of codeword-pair types in
certified C7 codes, compared with the asymptotic near-theta window T_theta from the pair law."""
import json, itertools, collections
import numpy as np
CERT = "/home/callard/shannon/external/c7_proof_bundle/certificates/"
WIN = {0: (0.0, 0.2857143), 1: (0.0282946, 0.5431340), 2: (0.1075743, 0.4638542), 3: (0.2221369, 0.3492917)}
for fn in ("witness_k3_33.json", "witness_k5_367.json"):
    with open(CERT + fn) as fh:
        C = np.array(json.load(fh)["words"])
    M, n = C.shape
    D = (C[:, None, :] - C[None, :, :]) % 7
    D = np.minimum(D, 7 - D)
    iu = np.triu_indices(M, 1)
    hist = np.stack([(D[iu] == c).sum(1) for c in range(4)], 1)  # per pair counts
    types = collections.Counter(map(tuple, hist))
    tot = len(iu[0])
    best = types.most_common(3)
    avg = hist.mean(0) / n
    print(f"{fn}: M={M} n={n}; avg class histogram {np.round(avg,4)}; window {WIN}")
    for t, cnt in best:
        tt = np.array(t) / n
        inside = all(WIN[c][0] - 1e-9 <= tt[c] <= WIN[c][1] + 1e-9 for c in range(4))
        print(f"   type {t} share {cnt/tot:.4f} hist {np.round(tt,3)} inside window: {inside}")
